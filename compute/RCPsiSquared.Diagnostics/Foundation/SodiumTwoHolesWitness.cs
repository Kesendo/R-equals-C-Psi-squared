using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using RCPsiSquared.Core.Symmetry;
using GM = RCPsiSquared.Core.Numerics.GaussianRationalMatrix;
using Mat = RCPsiSquared.Core.Numerics.GaussianRational[,];
using Cell = RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell;
using Model = RCPsiSquared.Diagnostics.Foundation.SodiumTopOrdersWitness.Model;
using Vec = System.Collections.Generic.Dictionary<RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell, RCPsiSquared.Core.Numerics.GaussianRational>;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The sodium chain's coherence order 3n − 2, two holes, live (<c>experiments/nmr/THE_SODIUM_CHAIN_TOP_ORDERS.md</c>, the
/// section on the top coherence orders), a child of <see cref="SodiumChainWitness"/> that does not depend on its user point.
/// The model and the builder are <see cref="SodiumTopOrdersWitness"/>'s (n spins 3/2 on a graph, Core's T₂ₘ generator per
/// nucleus, a·I_zI_z + b·(I₊I₋ + I₋I₊) per bond, the cells acted on one at a time by <see cref="CoupledSpinCells"/>), exact
/// over ℚ(i), every comparison ==.
///
/// <para>A hole is a nucleus and a side, a step one level down from the top cell |3/2…⟩⟨−3/2…| on the ket or up on the bra;
/// the cells of order 3n − 2 are the multisets of two holes, n(2n + 1), of three kinds: both on the ket (C(n + 1, 2)), one
/// on each side (n²), both on the bra (C(n + 1, 2)). Two holes on one nucleus and one side are the doublons
/// D^ket_j = |−1/2 on j⟩⟨bottom| and D^bra_j = |top⟩⟨1/2 on j|, triple quanta on every other nucleus. Each pair of jumps
/// runs at one rate throughout but in the control that says otherwise; s_B is the rung of the bright set B
/// (<see cref="SodiumChainMirrorLadderClaim.TwiceCentre(IReadOnlyList{ValueTuple{long, long, long}}, int)"/> halved), and for a
/// 2 × 2 with mean μ, δ² = (λ − μ)², the same for both eigenvalues.</para>
///
/// <para>What is read, at drawn rational points; the models are identical nuclei except for the kinds and (4), which draw
/// a and b per bond and rates per nucleus, and the per-nucleus readings and controls named. (1) The kinds: H alone keeps
/// them apart, relaxation joins them; no √3 step (ladder squares 12) acts on a cell of the mixed kind, and at least one acts
/// on every doublon. (2) The whole block: with one offset ω it is carried onto its complex conjugate by X ↦ (F X F)†, F the
/// flip m ↦ −m on every nucleus, B[F(r), F(c)] = conj(B[r, c]) − 2i(3n − 2)ω·δ_rc entry by entry in the gauge, also with q,
/// a, b and rates per nucleus (controls: unequal up and down rates, offsets per nucleus), so its spectrum is closed under a
/// horizontal mirror and a reflection about the mean and a vertical mirror are one test. The parts with 0, 1, 2 bright
/// nuclei are closed under the Ising coupling, each with third centred moment 0. At J₀ = 0 the third and fifth centred
/// moments vanish under the Ising coupling and under the truncation at equal splittings (the page proves every odd one),
/// and under the full coupling the third vanishes and the fifth does not, while with J₁ = 0 or J₂ = 0 both vanish. At the drawn
/// J₀ ≠ 0, tr((B − μ)³) is not zero under the Ising and the full coupling. (3) The staggered doublons: with ε_j a sublattice sign of the graph
/// of the bonds with b ≠ 0, span{Σ ε_j D^ket_j, Σ ε_j D^bra_j}, its 2 × 2 with mean −s_B − i(3n − 2)ω for one nucleus B and
/// δ² = 9J₂² − c², c_j = 2q_j + 3Σ_k a_jk: invariant on the pair and the rings of four and six; not on the path of three,
/// the open chain of four or the star of four (Σ_k a_jk differing) nor on the ring of three with b on every bond (not
/// bipartite); invariant again at a = 0 and on the open chain of four with q per nucleus evening out c_j; on the ring of
/// three with b = 0 on one bond; on the ring of four with b per bond and with J₁ per nucleus, not with q, J₀, J₂ or the
/// offset per nucleus, nor with one sign on every nucleus (the √3 step acts). (4) Under the page's truncation at equal
/// splittings, one offset, each nucleus's {D^ket_j, D^bra_j} is closed, any a and b per bond and any rates per nucleus,
/// mean −s_B − i(3n − 2)ω for B = {j} and δ² = 9J₂,j² − c_j²; under the full coupling it is not. (5) The mixed kind:
/// Σ X_jk |ket hole j⟩⟨bra hole k| with the matrix X antisymmetric and commuting with K is an eigenoperator at
/// −s_B − i(3n − 2)ω for two nuclei B on the rings of three and four (X circulant) and the star of four (X on the leaves),
/// and on the ring of three with J₂ per nucleus; J₁, J₀ or the offset per nucleus break it, and on the open chain of four
/// and the pair (K a Jacobi matrix, simple spectrum) the chosen X is none.</para>
///
/// <para>Stays in the scout (<c>ClaudeTasks/2026-12-14-ordnung-3n-2</c>, local): the factor patterns of the characteristic
/// polynomial over ℚ(i).</para>
///
/// <para>Typed home <see cref="SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumTwoHolesWitness : IInspectable
{
    private static readonly SpinSpace Spin32 = SpinSpace.Of(3);

    private static readonly IReadOnlyDictionary<string, (int N, (int A, int B)[] Bonds)> G =
        new Dictionary<string, (int, (int, int)[])>
        {
            ["pair"] = (2, new[] { (0, 1) }),
            ["path of three"] = (3, new[] { (0, 1), (1, 2) }),
            ["ring of three"] = (3, new[] { (0, 1), (1, 2), (2, 0) }),
            ["open chain of four"] = (4, new[] { (0, 1), (1, 2), (2, 3) }),
            ["ring of four"] = (4, new[] { (0, 1), (1, 2), (2, 3), (3, 0) }),
            ["star of four"] = (4, new[] { (0, 1), (0, 2), (0, 3) }),
            ["ring of six"] = (6, Enumerable.Range(0, 6).Select(i => (i, (i + 1) % 6)).ToArray()),
        };

    // ===== records =====

    /// <summary>The kinds at one n.</summary>
    public sealed record KindCount(int N, int Total, int KetKet, int Mixed, int BraBra)
    {
        public bool Holds => Total == N * (2 * N + 1) && KetKet == N * (N + 1) / 2 && Mixed == N * N && BraBra == N * (N + 1) / 2;
    }

    /// <summary>One graph under H alone and under L: entries between kinds.</summary>
    public sealed record KindSeparation(string Name, int Leak, int CrossUnderH, int CrossUnderL, bool NoSqrtThreeOnMixed, bool SqrtThreeOnEveryD)
    {
        public bool Holds => Leak == 0 && CrossUnderH == 0 && CrossUnderL > 0 && NoSqrtThreeOnMixed && SqrtThreeOnEveryD;
    }

    /// <summary>The whole block on one graph.</summary>
    public sealed record WholeBlock(string Name, int Dim, int Leak, bool HorizontalMirror, bool MirrorAtPerNucleusValues, bool MirrorBrokenAtUnequalRates,
        bool MirrorBrokenAtOffsetsPerNucleus, GaussianRational P3, GaussianRational IsingP3, int IsingParts, bool IsingPartsClosed,
        bool IsingPartsP3Zero, bool IsingOddZeroAtJ0Zero, bool TruncationOddZeroAtJ0Zero, GaussianRational FullP3AtJ0Zero,
        GaussianRational FullP5AtJ0Zero, bool FullOddZeroAtJ0ZeroWithJ1OrJ2Zero)
    {
        public bool Holds => Leak == 0 && HorizontalMirror && MirrorAtPerNucleusValues && MirrorBrokenAtUnequalRates && MirrorBrokenAtOffsetsPerNucleus
                             && !P3.IsZero && !IsingP3.IsZero && IsingParts == 3 && IsingPartsClosed && IsingPartsP3Zero
                             && IsingOddZeroAtJ0Zero && TruncationOddZeroAtJ0Zero && FullP3AtJ0Zero.IsZero && !FullP5AtJ0Zero.IsZero
                             && FullOddZeroAtJ0ZeroWithJ1OrJ2Zero;
    }

    /// <summary>The staggered doublons on one setting: invariant or not, and where invariant the 2 × 2's mean and δ².</summary>
    public sealed record Staggered(string Label, bool Expected, bool OneGaugeFactor, bool Invariant, bool MeanAsStated, bool DeltaSquaredAsStated)
    {
        public bool Holds => OneGaugeFactor && Invariant == Expected && (!Invariant || (MeanAsStated && DeltaSquaredAsStated));
    }

    /// <summary>One nucleus's doublon pair under the truncation and under the full coupling.</summary>
    public sealed record OnItsNucleus(string Name, int Nuclei, bool AllClosedUnderTruncation, bool MeansAsStated, bool DeltasAsStated, bool NoneClosedUnderFullCoupling)
    {
        public bool Holds => AllClosedUnderTruncation && MeansAsStated && DeltasAsStated && NoneClosedUnderFullCoupling;
    }

    /// <summary>The antisymmetric mixed-kind operator on one setting.</summary>
    public sealed record Antisymmetric(string Label, bool Expected, bool OneGaugeFactor, bool Eigenoperator, GaussianRational? Value, bool ValueAsStated)
    {
        public bool Holds => OneGaugeFactor && Eigenoperator == Expected && (!Eigenoperator || ValueAsStated);
    }

    public SodiumTwoHolesWitness()
    {
        // gate 1: the kinds
        Kinds = new[] { 2, 3, 4 }.Select(n =>
        {
            var c = Empty(n);
            var cells = c.CellsOfOrder(3 * n - 2).ToArray();
            return new KindCount(n, cells.Length, cells.Count(x => KindOf(c, x) == 0), cells.Count(x => KindOf(c, x) == 1),
                cells.Count(x => KindOf(c, x) == 2));
        }).ToArray();

        var draw = new DeterministicRationals(20261214);
        Separations = new[] { "ring of three", "star of four" }.Select(name => ReadSeparation(name, draw)).ToArray();

        // gate 2: the whole block
        Wholes = new[] { "pair", "ring of three", "open chain of four" }.Select(name => ReadWhole(name, draw)).ToArray();

        // gate 3: the staggered doublons
        var st = new List<Staggered>();
        foreach (var (name, expected) in new[] { ("pair", true), ("ring of four", true), ("ring of six", true),
                     ("path of three", false), ("open chain of four", false), ("star of four", false) })
        {
            var m = Uniform(name, draw);
            st.Add(ReadStaggered(name, m, Sublattice(m), expected));
        }
        foreach (var name in new[] { "path of three", "open chain of four", "star of four" })
        {
            var m = Uniform(name, draw);
            m = m with { A = m.A.Select(_ => BigRational.Zero).ToArray() };
            st.Add(ReadStaggered($"{name} at a = 0", m, Sublattice(m), true));
        }
        var r3 = Uniform("ring of three", draw);
        r3 = r3 with { B = r3.B.Select((b, e) => e == 2 ? BigRational.Zero : b).ToArray() };
        st.Add(ReadStaggered("ring of three with b = 0 on one bond", r3, Sublattice(r3), true));
        var r4 = Uniform("ring of four", draw);
        st.Add(ReadStaggered("ring of four with b per bond", r4 with { B = r4.B.Select((b, e) => b + new BigRational(e, 3)).ToArray() }, Sublattice(r4), true));
        st.Add(ReadStaggered("ring of four with q per nucleus", r4 with { Q = r4.Q.Select((q, k) => k == 1 ? q + 1 : q).ToArray() }, Sublattice(r4), false));
        st.Add(ReadStaggered("ring of four with J₀ per nucleus", r4 with { Rates = r4.Rates.Select((r, k) => k == 1 ? (r.J0 + 1, r.J1, r.J2) : r).ToArray() }, Sublattice(r4), false));
        st.Add(ReadStaggered("ring of four with J₂ per nucleus", r4 with { Rates = r4.Rates.Select((r, k) => k == 1 ? (r.J0, r.J1, r.J2 + 1) : r).ToArray() }, Sublattice(r4), false));
        st.Add(ReadStaggered("ring of four with an offset per nucleus", r4 with { Omega = r4.Omega.Select((w, k) => k == 1 ? w + 1 : w).ToArray() }, Sublattice(r4), false));
        st.Add(ReadStaggered("ring of four with J₁ per nucleus", r4 with { Rates = r4.Rates.Select((r, k) => k == 1 ? (r.J0, r.J1 + 1, r.J2) : r).ToArray() }, Sublattice(r4), true));
        st.Add(ReadStaggered("ring of four with one sign on every nucleus", r4, Enumerable.Repeat(1, 4).ToArray(), false));
        // the open chain of four with q per nucleus chosen so that c_j = 2q_j + 3Σ_k a_jk agrees on every nucleus
        var c4k = Uniform("open chain of four", draw);
        c4k = c4k with { Q = Enumerable.Range(0, 4).Select(k => c4k.Q[0] - new BigRational(3, 2) * IsingSum(c4k, k)).ToArray() };
        st.Add(ReadStaggered("open chain of four with q per nucleus evening out c_j", c4k, Sublattice(c4k), true));
        var r3all = Uniform("ring of three", draw);
        st.Add(ReadStaggered("ring of three, b on every bond (not bipartite)", r3all, Sublattice(r3all), false));
        StaggeredReadings = st;

        // gate 4: the doublons on their nucleus under the truncation
        Nuclei = new[] { "pair", "ring of three", "open chain of four", "ring of four", "star of four" }
            .Select(name => ReadOnItsNucleus(name, draw)).ToArray();

        // gate 5: the antisymmetric mixed-kind operator
        var anti = new List<Antisymmetric>();
        var m3 = Uniform("ring of three", draw);
        anti.Add(ReadAntisymmetric("ring of three, X circulant", m3, new long[,] { { 0, 1, -1 }, { -1, 0, 1 }, { 1, -1, 0 } }, true));
        var s4 = Uniform("star of four", draw);
        anti.Add(ReadAntisymmetric("star of four, X on the leaves", s4, new long[,] { { 0, 0, 0, 0 }, { 0, 0, 1, -1 }, { 0, -1, 0, 1 }, { 0, 1, -1, 0 } }, true));
        var c4 = Uniform("open chain of four", draw);
        anti.Add(ReadAntisymmetric("open chain of four (control)", c4, new long[,] { { 0, 1, 0, 0 }, { -1, 0, 0, 0 }, { 0, 0, 0, 1 }, { 0, 0, -1, 0 } }, false));
        var p2 = Uniform("pair", draw);
        anti.Add(ReadAntisymmetric("pair (control)", p2, new long[,] { { 0, 1 }, { -1, 0 } }, false));
        var r4a = Uniform("ring of four", draw);
        var x4 = new long[,] { { 0, 1, 0, -1 }, { -1, 0, 1, 0 }, { 0, -1, 0, 1 }, { 1, 0, -1, 0 } };
        anti.Add(ReadAntisymmetric("ring of four, X circulant", r4a, x4, true));
        var x3 = new long[,] { { 0, 1, -1 }, { -1, 0, 1 }, { 1, -1, 0 } };
        anti.Add(ReadAntisymmetric("ring of three with J₂ per nucleus", m3 with { Rates = m3.Rates.Select((r, k) => k == 1 ? (r.J0, r.J1, r.J2 + 1) : r).ToArray() }, x3, true));
        anti.Add(ReadAntisymmetric("ring of three with J₁ per nucleus (control)", m3 with { Rates = m3.Rates.Select((r, k) => k == 1 ? (r.J0, r.J1 + 1, r.J2) : r).ToArray() }, x3, false));
        anti.Add(ReadAntisymmetric("ring of three with J₀ per nucleus (control)", m3 with { Rates = m3.Rates.Select((r, k) => k == 1 ? (r.J0 + 1, r.J1, r.J2) : r).ToArray() }, x3, false));
        anti.Add(ReadAntisymmetric("ring of three with an offset per nucleus (control)", m3 with { Omega = m3.Omega.Select((w, k) => k == 1 ? w + 1 : w).ToArray() }, x3, false));
        Antisymmetrics = anti;
    }

    // ===== results =====

    public IReadOnlyList<KindCount> Kinds { get; }
    public IReadOnlyList<KindSeparation> Separations { get; }
    public IReadOnlyList<WholeBlock> Wholes { get; }
    public IReadOnlyList<Staggered> StaggeredReadings { get; }
    public IReadOnlyList<OnItsNucleus> Nuclei { get; }
    public IReadOnlyList<Antisymmetric> Antisymmetrics { get; }

    public bool KindsHold => Kinds.All(k => k.Holds) && Separations.All(s => s.Holds);
    public bool WholeBlocksHold => Wholes.All(w => w.Holds);
    public bool StaggeredHold => StaggeredReadings.All(s => s.Holds) && StaggeredReadings.Any(s => s.Invariant) && StaggeredReadings.Any(s => !s.Invariant);
    public bool NucleiHold => Nuclei.All(x => x.Holds);
    public bool AntisymmetricHold => Antisymmetrics.All(a => a.Holds);
    public bool Holds => KindsHold && WholeBlocksHold && StaggeredHold && NucleiHold && AntisymmetricHold;

    // ===== cells =====

    private static CoupledSpinCells Empty(int n) => new(Spin32, Enumerable.Range(0, n).Select(_ => GM.Zero(16)).ToArray());

    /// <summary>0 both holes on the ket, 1 one on each side, 2 both on the bra.</summary>
    private static int KindOf(CoupledSpinCells c, Cell x)
    {
        int ketHoles = 0;
        for (int k = 0; k < c.Sites; k++) ketHoles += c.LevelOf(x.Ket, k);
        return 2 - ketHoles;
    }

    private static Cell DKet(CoupledSpinCells c, int j) =>
        new(c.StateOf(Enumerable.Range(0, c.Sites).Select(k => k == j ? 2 : 0).ToArray()), c.StateOf(Enumerable.Repeat(3, c.Sites).ToArray()));

    private static Cell DBra(CoupledSpinCells c, int j) =>
        new(c.StateOf(new int[c.Sites]), c.StateOf(Enumerable.Range(0, c.Sites).Select(k => k == j ? 1 : 3).ToArray()));

    /// <summary>|ket hole j⟩⟨bra hole k|: the ket at 1/2 on j, the bra at −1/2 on k.</summary>
    private static Cell Mixed(CoupledSpinCells c, int j, int k) =>
        new(c.StateOf(Enumerable.Range(0, c.Sites).Select(i => i == j ? 1 : 0).ToArray()),
            c.StateOf(Enumerable.Range(0, c.Sites).Select(i => i == k ? 2 : 3).ToArray()));

    private static bool Bright(int lKet, int lBra) => ZZ(lKet) != ZZ(lBra);
    private static int ZZ(int l) => l == 0 || l == 3 ? 1 : -1;

    private static int BrightCount(CoupledSpinCells c, Cell x) =>
        Enumerable.Range(0, c.Sites).Count(k => Bright(c.LevelOf(x.Ket, k), c.LevelOf(x.Bra, k)));

    private static Cell Reversed(CoupledSpinCells c, Cell x)
    {
        int Flip(int s) => c.StateOf(Enumerable.Range(0, c.Sites).Select(k => 3 - c.LevelOf(s, k)).ToArray());
        return new Cell(Flip(x.Bra), Flip(x.Ket));
    }

    // ===== vectors =====

    private static Vec Apply(CoupledSpinCells c, Vec v)
    {
        var acc = new Vec();
        foreach (var (cell, w) in v)
            foreach (var (image, value) in c.Apply(cell))
                acc[image] = acc.TryGetValue(image, out var old) ? old + value * w : value * w;
        foreach (var k in acc.Where(kv => kv.Value.IsZero).Select(kv => kv.Key).ToList()) acc.Remove(k);
        return acc;
    }

    private static GaussianRational At(Vec v, Cell c) => v.TryGetValue(c, out var x) ? x : GaussianRational.Zero;

    /// <summary>Whether L keeps span{v₀, v₁} (disjoint supports), and its 2 × 2.</summary>
    private static (bool Invariant, Mat M) SpanOf(CoupledSpinCells c, Vec v0, Vec v1)
    {
        var m = GM.Zero(2);
        var basis = new[] { v0, v1 };
        bool ok = true;
        for (int col = 0; col < 2; col++)
        {
            var img = Apply(c, basis[col]);
            for (int row = 0; row < 2; row++)
            {
                var (cell, w) = basis[row].First();
                m[row, col] = At(img, cell) / w;
            }
            var keys = new HashSet<Cell>(img.Keys);
            keys.UnionWith(v0.Keys);
            keys.UnionWith(v1.Keys);
            foreach (var k in keys)
                if (At(img, k) != m[0, col] * At(v0, k) + m[1, col] * At(v1, k)) { ok = false; break; }
        }
        return (ok, m);
    }

    private static GaussianRational DeltaSquared(Mat m)
    {
        var h = (m[0, 0] - m[1, 1]) / 2;
        return h * h + m[0, 1] * m[1, 0];
    }

    // ===== models =====

    /// <summary>Identical nuclei: one q, one offset, one rate triple, one a and one b on every bond.</summary>
    private static Model Uniform(string name, DeterministicRationals d)
    {
        var (n, bonds) = G[name];
        long j0 = d.Next(2, 20), j1 = d.Next(2, 20), j2 = d.Next(2, 20);
        var q = d.NonZero(29, 7);
        var w = d.NonZero(20, 7);
        var a = d.NonZero(20, 7);
        var b = d.NonZero(20, 5);
        return new Model(n, bonds, Enumerable.Repeat(q, n).ToArray(), Enumerable.Repeat(w, n).ToArray(),
            Enumerable.Repeat((j0, j1, j2), n).ToArray(), bonds.Select(_ => a).ToArray(), bonds.Select(_ => b).ToArray());
    }

    /// <summary>Per bond a and b, per nucleus rates, one q and one offset.</summary>
    private static Model PerBond(string name, DeterministicRationals d)
    {
        var (n, bonds) = G[name];
        var q = d.NonZero(29, 7);
        var w = d.NonZero(20, 7);
        return new Model(n, bonds, Enumerable.Repeat(q, n).ToArray(), Enumerable.Repeat(w, n).ToArray(),
            Enumerable.Range(0, n).Select(_ => (d.Next(2, 20), d.Next(2, 20), d.Next(2, 20))).ToArray(),
            bonds.Select(_ => d.NonZero(20, 7)).ToArray(), bonds.Select(_ => d.NonZero(20, 5)).ToArray());
    }

    /// <summary>A sublattice sign of the graph of the bonds with b ≠ 0 (component of nucleus 0 first, then each further one).</summary>
    private static int[] Sublattice(Model m)
    {
        var col = new int?[m.N];
        for (int start = 0; start < m.N; start++)
        {
            if (col[start] is not null) continue;
            col[start] = 1;
            bool changed = true;
            while (changed)
            {
                changed = false;
                for (int e = 0; e < m.Bonds.Length; e++)
                {
                    if (m.B[e].IsZero) continue;
                    var (x, y) = m.Bonds[e];
                    if (col[x] is { } cx && col[y] is null) { col[y] = -cx; changed = true; }
                    if (col[y] is { } cy && col[x] is null) { col[x] = -cy; changed = true; }
                }
            }
        }
        return col.Select(x => x!.Value).ToArray();
    }

    private static BigRational IsingSum(Model m, int j)
    {
        var s = BigRational.Zero;
        for (int e = 0; e < m.Bonds.Length; e++)
            if (m.Bonds[e].A == j || m.Bonds[e].B == j) s += m.A[e];
        return s;
    }

    private static BigRational HalfTwiceCentre(Model m, int mask) => SodiumChainMirrorLadderClaim.TwiceCentre(m.Rates, mask) / (BigRational)2;

    // ===== readings =====

    private static KindSeparation ReadSeparation(string name, DeterministicRationals d)
    {
        var m = PerBond(name, d);
        var hOnly = m with { Rates = m.Rates.Select(_ => (0L, 0L, 0L)).ToArray() };
        var cH = SodiumTopOrdersWitness.Build(hOnly);
        var cL = SodiumTopOrdersWitness.Build(m);
        var cells = cH.CellsOfOrder(3 * m.N - 2).ToArray();
        var bH = cH.Restrict(cells, out int leakH);
        var bL = cL.Restrict(cells, out int leakL);
        int Cross(Mat b)
        {
            int k = 0;
            for (int r = 0; r < cells.Length; r++)
                for (int col = 0; col < cells.Length; col++)
                    if (!b[r, col].IsZero && KindOf(cH, cells[r]) != KindOf(cH, cells[col])) k++;
            return k;
        }
        bool noRootOnMixed = cells.Where(x => KindOf(cL, x) == 1).All(x => !cL.FlipFlopLadderSquares(x).Contains(12));
        bool rootOnD = Enumerable.Range(0, m.N).All(j =>
            cL.FlipFlopLadderSquares(DKet(cL, j)).Contains(12) && cL.FlipFlopLadderSquares(DBra(cL, j)).Contains(12));
        return new KindSeparation(name, leakH + leakL, Cross(bH), Cross(bL), noRootOnMixed, rootOnD);
    }

    /// <summary>tr((B − μ)^k), μ = tr B / dim.</summary>
    private static GaussianRational CentredMoment(Mat b, int k)
    {
        int n = b.GetLength(0);
        var tr = GaussianRational.Zero;
        for (int i = 0; i < n; i++) tr += b[i, i];
        var a = GM.Subtract(b, GM.Scale(GM.Identity(n), tr / n));
        var p = a;
        for (int i = 1; i < k; i++) p = GM.Multiply(p, a);
        var s = GaussianRational.Zero;
        for (int i = 0; i < n; i++) s += p[i, i];
        return s;
    }

    private static GaussianRational CentredThirdMoment(Mat b) => CentredMoment(b, 3);

    /// <summary>B[F(r), F(c)] = conj(B[r, c]) − 2i(3n − 2)ω·δ_rc, F the cell map X ↦ (FXF)†, ω the first nucleus's offset.</summary>
    private static bool MirrorHolds(CoupledSpinCells c, Cell[] cells, Mat b, Model m)
    {
        var index = cells.Select((x, i) => (x, i)).ToDictionary(t => t.x, t => t.i);
        int n = cells.Length;
        var p = cells.Select(x => index[Reversed(c, x)]).ToArray();
        var shift = new GaussianRational(BigRational.Zero, -2 * (3 * m.N - 2) * m.Omega[0]);
        for (int r = 0; r < n; r++)
            for (int col = 0; col < n; col++)
            {
                var want = b[r, col].Conjugate + (r == col ? shift : GaussianRational.Zero);
                if (b[p[r], p[col]] != want) return false;
            }
        return true;
    }

    private static WholeBlock ReadWhole(string name, DeterministicRationals d)
    {
        var m = Uniform(name, d);
        var c = SodiumTopOrdersWitness.Build(m);
        var cells = c.CellsOfOrder(3 * m.N - 2).ToArray();
        var b = c.Restrict(cells, out int leak);
        bool mirror = MirrorHolds(c, cells, b, m);
        // per nucleus: q, a and b per bond, rates per nucleus, one offset
        var per = PerBond(name, d);
        per = per with { Q = per.Q.Select((q, k) => q + new BigRational(k, 5)).ToArray() };
        var cp = SodiumTopOrdersWitness.Build(per);
        bool mirrorPer = MirrorHolds(cp, cells, cp.Restrict(cells, out _), per);
        var unequal = m with { Lowering = m.Rates.Select(r => (r.J1 + 1, r.J2 + 2)).ToArray() };
        var cu = SodiumTopOrdersWitness.Build(unequal);
        bool broken = !MirrorHolds(cu, cells, cu.Restrict(cells, out _), unequal);
        var spread = m with { Omega = m.Omega.Select((w, k) => w + k).ToArray() };
        var cs = SodiumTopOrdersWitness.Build(spread);
        bool brokenByOffsets = !MirrorHolds(cs, cells, cs.Restrict(cells, out _), spread);
        var p3 = CentredThirdMoment(b);

        var ising = m with { B = m.B.Select(_ => BigRational.Zero).ToArray() };
        var ci = SodiumTopOrdersWitness.Build(ising);
        var isingP3 = CentredThirdMoment(ci.Restrict(cells, out _));

        // at J₀ = 0 the rungs coincide: the Ising and the truncated block have vanishing odd moments, the full coupling not
        var flat = m with { Rates = m.Rates.Select(r => (0L, r.J1, r.J2)).ToArray() };
        bool OddZero(Mat x) => CentredMoment(x, 3).IsZero && CentredMoment(x, 5).IsZero;
        bool isingFlat = OddZero(SodiumTopOrdersWitness.Build(flat with { B = flat.B.Select(_ => BigRational.Zero).ToArray() }).Restrict(cells, out _));
        bool truncFlat = OddZero(SodiumTopOrdersWitness.Build(flat, secular: true).Restrict(cells, out _));
        var fullFlat = SodiumTopOrdersWitness.Build(flat).Restrict(cells, out _);
        bool fullNoJ1 = OddZero(SodiumTopOrdersWitness.Build(flat with { Rates = flat.Rates.Select(r => (0L, 0L, r.J2)).ToArray() }).Restrict(cells, out _));
        bool fullNoJ2 = OddZero(SodiumTopOrdersWitness.Build(flat with { Rates = flat.Rates.Select(r => (0L, r.J1, 0L)).ToArray() }).Restrict(cells, out _));
        var parts = cells.GroupBy(x => BrightCount(ci, x)).ToArray();
        bool closed = true, zero = true;
        foreach (var part in parts)
        {
            var pb = ci.Restrict(part.ToArray(), out int pl);
            closed &= pl == 0;
            zero &= CentredThirdMoment(pb).IsZero;
        }
        return new WholeBlock(name, cells.Length, leak, mirror, mirrorPer, broken, brokenByOffsets, p3, isingP3, parts.Length, closed, zero,
            isingFlat, truncFlat, CentredMoment(fullFlat, 3), CentredMoment(fullFlat, 5), fullNoJ1 && fullNoJ2);
    }

    private static Staggered ReadStaggered(string label, Model m, int[] sign, bool expected)
    {
        var c = SodiumTopOrdersWitness.Build(m);
        var vk = new Vec();
        var vb = new Vec();
        for (int j = 0; j < m.N; j++)
        {
            vk[DKet(c, j)] = (GaussianRational)sign[j];
            vb[DBra(c, j)] = (GaussianRational)sign[j];
        }
        bool oneFactor = vk.Keys.Select(c.GaugeFactorSquared).Distinct().Count() == 1 && vb.Keys.Select(c.GaugeFactorSquared).Distinct().Count() == 1;
        var (inv, mm) = SpanOf(c, vk, vb);
        bool mean = false, delta = false;
        if (inv)
        {
            var half = (mm[0, 0] + mm[1, 1]) / 2;
            mean = half == new GaussianRational(-HalfTwiceCentre(m, 1), -(3 * m.N - 2) * m.Omega[0]);
            var kappa = 2 * m.Q[0] + 3 * IsingSum(m, 0);
            var j2 = (BigRational)m.Rates[0].J2;
            delta = DeltaSquared(mm) == (GaussianRational)(9 * j2 * j2 - kappa * kappa);
        }
        return new Staggered(label, expected, oneFactor, inv, mean, delta);
    }

    private static OnItsNucleus ReadOnItsNucleus(string name, DeterministicRationals d)
    {
        var m = PerBond(name, d);
        var trunc = SodiumTopOrdersWitness.Build(m, secular: true);
        var full = SodiumTopOrdersWitness.Build(m);
        bool closed = true, means = true, deltas = true, noneFull = true;
        for (int j = 0; j < m.N; j++)
        {
            var pair = new[] { DKet(trunc, j), DBra(trunc, j) };
            var b = trunc.Restrict(pair, out int leak);
            closed &= leak == 0;
            var half = (b[0, 0] + b[1, 1]) / 2;
            means &= half == new GaussianRational(-HalfTwiceCentre(m, 1 << j), -(3 * m.N - 2) * m.Omega[0]);
            var kappa = 2 * m.Q[j] + 3 * IsingSum(m, j);
            var j2 = (BigRational)m.Rates[j].J2;
            deltas &= DeltaSquared(b) == (GaussianRational)(9 * j2 * j2 - kappa * kappa);
            full.Restrict(pair, out int fullLeak);
            noneFull &= fullLeak > 0;
        }
        return new OnItsNucleus(name, m.N, closed, means, deltas, noneFull);
    }

    private static Antisymmetric ReadAntisymmetric(string label, Model m, long[,] x, bool expected)
    {
        var c = SodiumTopOrdersWitness.Build(m);
        var v = new Vec();
        for (int j = 0; j < m.N; j++)
            for (int k = 0; k < m.N; k++)
                if (x[j, k] != 0) v[Mixed(c, j, k)] = (GaussianRational)(BigRational)x[j, k];
        bool oneFactor = v.Keys.Select(c.GaugeFactorSquared).Distinct().Count() == 1;
        var img = Apply(c, v);
        var (cell0, w0) = v.First();
        var value = At(img, cell0) / w0;
        var keys = new HashSet<Cell>(img.Keys);
        keys.UnionWith(v.Keys);
        bool eigen = keys.All(k => At(img, k) == value * At(v, k));
        var want = new GaussianRational(-HalfTwiceCentre(m, 3), -(3 * m.N - 2) * m.Omega[0]);
        return new Antisymmetric(label, expected, oneFactor, eigen, eigen ? value : null, eigen && value == want);
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumTwoHolesWitness (the order 3n − 2: two holes)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"the cells of order 3n − 2 {Verdict(KindsHold, "are n(2n + 1) multisets of two holes in three kinds, which H alone keeps apart and relaxation joins; no √3 step acts on the mixed kind", "are NOT as stated")}; " +
        $"the whole block {Verdict(WholeBlocksHold, "has its spectrum closed under a horizontal mirror (through X ↦ (FXF)†) at one offset and equal up and down rates; at J₀ = 0 its third and fifth centred moments vanish under the Ising coupling and the truncation, and under the full coupling with J₁, J₂ > 0 the fifth does not", "is NOT as stated")}; " +
        $"the staggered doublons {Verdict(StaggeredHold, "carry an invariant 2 × 2 at −s_B for one nucleus B on the graphs read where the bonds with b ≠ 0 are bipartite and c_j = 2q_j + 3Σ_k a_jk, J₀, J₂ and the offset agree on every nucleus, and not in the controls read", "do NOT behave as stated")}; " +
        $"under the truncation {Verdict(NucleiHold, "each nucleus keeps its doublon pair, mean −s_B for B = {j}, (λ − mean)² = 9J₂,j² − c_j²", "the doublon pairs are NOT as stated")}; " +
        $"the antisymmetric mixed operator, with J₀, J₁ and the offset the same on every nucleus, {Verdict(AntisymmetricHold, "is an eigenoperator at −s_B for two nuclei B where K has a repeated eigenvalue", "is NOT as stated")}.";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode(
                displayName: "the kinds",
                summary: string.Join("; ", Kinds.Select(k => $"n = {k.N}: {k.Total} cells, {k.KetKet} + {k.Mixed} + {k.BraBra} ({Verdict(k.Holds, "as stated", "NOT as stated")})")) +
                         ". " + string.Join("; ", Separations.Select(s =>
                             $"{s.Name}: leak {s.Leak}, entries between kinds under H alone {s.CrossUnderH}, under L {s.CrossUnderL}, " +
                             $"√3 steps on the mixed kind {Verdict(s.NoSqrtThreeOnMixed, "none", "SOME")}, on every doublon {Verdict(s.SqrtThreeOnEveryD, "yes", "NO")}")) + ".",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the whole block",
                summary: string.Join("; ", Wholes.Select(w =>
                    $"{w.Name} ({w.Dim} cells): leak {w.Leak}, horizontal mirror {Verdict(w.HorizontalMirror && w.MirrorAtPerNucleusValues, "exact, also with q, a, b and rates per nucleus", "FAILS")} (unequal up and down rates {Verdict(w.MirrorBrokenAtUnequalRates, "break it", "do NOT break it")}, " +
                    $"offsets per nucleus {Verdict(w.MirrorBrokenAtOffsetsPerNucleus, "break it", "do NOT break it")}); at J₀ ≠ 0 tr((B − μ)³) = {w.P3}, under the Ising coupling {w.IsingP3}; " +
                    $"its {w.IsingParts} bright parts {Verdict(w.IsingPartsClosed, "closed", "NOT closed")} with third moment {Verdict(w.IsingPartsP3Zero, "0 each", "NOT 0")}; at J₀ = 0 the third and fifth moments " +
                    $"{Verdict(w.IsingOddZeroAtJ0Zero && w.TruncationOddZeroAtJ0Zero, "vanish under the Ising coupling and the truncation", "do NOT vanish under Ising and truncation")}, under the full coupling {w.FullP3AtJ0Zero} and {w.FullP5AtJ0Zero}, with J₁ = 0 or J₂ = 0 {Verdict(w.FullOddZeroAtJ0ZeroWithJ1OrJ2Zero, "both 0", "NOT both 0")}")) + ".",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the staggered doublons",
                summary: string.Join("; ", StaggeredReadings.Select(s =>
                    $"{s.Label}: {Verdict(s.Invariant, "invariant", "not invariant")} ({Verdict(s.Invariant == s.Expected, "as stated", "NOT as stated")})" +
                    (s.Invariant ? $", mean −s_B − i(3n − 2)ω {Verdict(s.MeanAsStated, "yes", "NO")}, δ² = 9J₂² − c² {Verdict(s.DeltaSquaredAsStated, "yes", "NO")}" : ""))) + ".",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the doublons on their nucleus under the truncation",
                summary: string.Join("; ", Nuclei.Select(x =>
                    $"{x.Name}: every {{D^k_j, D^b_j}} {Verdict(x.AllClosedUnderTruncation, "closed", "NOT closed")}, means −s_B for B = {{j}} {Verdict(x.MeansAsStated, "yes", "NO")}, " +
                    $"δ² = 9J₂,j² − c_j² {Verdict(x.DeltasAsStated, "yes", "NO")}, under the full coupling {Verdict(x.NoneClosedUnderFullCoupling, "none closed", "SOME closed")}")) + ".",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the antisymmetric mixed operator",
                summary: string.Join("; ", Antisymmetrics.Select(a =>
                    $"{a.Label}: {Verdict(a.Eigenoperator, $"an eigenoperator at {a.Value} ({Verdict(a.ValueAsStated, "−s_B − i(3n − 2)ω, B two nuclei", "NOT at −s_B")})", "no eigenoperator")}")) + ".",
                provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
