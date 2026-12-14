using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using RCPsiSquared.Core.Symmetry;
using Cell = RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The Ising coupling of the sodium chain, one 2 × 2 for each bit, live (<c>experiments/nmr/THE_SODIUM_CHAIN_ISING.md</c>,
/// section "The Ising coupling: one 2 × 2 for each bit"), a child of <see cref="SodiumChainWitness"/> that does not depend on
/// its user point. n spins 3/2 in Souza et al.'s labelling, each a pair of bits (level l = 2b₁ + b₂, b₁ the first bit),
/// each with its own quadrupolar relaxation, which keeps every bit's coherence order, under a Hamiltonian of Z strings on one
/// or two bits. On every block of fixed coherence letters L is a constant plus one term per bit in a population letter: in
/// that bit's letters I and Z, M_b = −diag(h_I, h_Z) − i·c_b·[[0, 1], [1, 0]], c_b = 2·Σ_a β_ab·s_a, with the heights of the
/// page (0 and 6J₂ on a first bit, 0 and 6J₁ on a second, 6J₁ and 0 on a second bit under a coherent first) and the
/// coherence letters' share 3(J₀ + J₁), 3(J₀ + J₂) or 3(J₁ + J₂) in the constant. Here it is read in the cells, where M_b
/// is [[−(h_I + h_Z)/2 − i·c_b, (h_Z − h_I)/2], [(h_Z − h_I)/2, −(h_I + h_Z)/2 + i·c_b]] on |0⟩⟨0| and |1⟩⟨1| of the bit.
/// The cells' gauge changes nothing here: at spin 3/2 the gauged one-site generator is the physical one, and a Hamiltonian
/// of Z strings is diagonal, the same in both frames.
///
/// <para>A different road from the page's verifier (<c>simulations/sodium_ising_chain.py</c>, the generator assembled from
/// the Pauli-string jumps in the letters I, Z, s₊, s₋): here L acts on the cells through <see cref="CoupledSpinCells"/>,
/// the one-site generator Core's <see cref="QuadrupolarGenerator"/> from the rank-2 tensors, the Z strings given as diagonal
/// one-site and two-site energies, exact over ℚ(i), ==. What is read: the identity on every cell at one, two and three
/// nuclei with a Z term on every bit and every pair of bits and rates per nucleus, and for the physical Hamiltonian
/// (offsets, splittings and the Ising couplings d·I_z ⊗ I_z through Core's secular Hamiltonian) on the chain and the
/// triangle of three, beside a control the drawn points tell apart (the second bit's heights without the dressing); the ladder read whole
/// off the generator, a consequence of the identity read on its own: the real part of L's trace over each block's cells is
/// −s_B times their number, B the nuclei with one coherent bit, −s_B read off
/// <see cref="SodiumChainMirrorLadderClaim.TwiceCentre(IReadOnlyList{ValueTuple{long, long, long}}, int)"/>, and not the rung of the first nucleus's other brightness, 3J₀ of
/// that nucleus away; a Z string on three bits makes a block's diagonal that is not a sum over its bits, while the strings on two bits
/// do not; and where it ends, the Ising generator moving one bit in an entry while the
/// central-transition flip-flop, the equal-splitting truncation and the full flip-flop move at least two, and the full
/// coupling keeping the total coherence order exactly while mixing the bits' own orders. Stays in the verifier: the
/// spectrum against the dense float generator, the free induction decay against the propagated one, and its chain of a
/// thousand.</para>
///
/// <para>Unequal up and down rates (the section of that name on its own page): with the lowering jumps T₂,₋₁ and T₂,₋₂ at rates of their
/// own the form holds with each population bit's |0⟩⟨0| left at 3r₋q and |1⟩⟨1| at 3r₊q, the arrow of the letters; read on every
/// cell at one, two and three nuclei, with the real part of each block's mean eigenvalue still on −s_B, each jump pair at the mean of its two rates
/// (<see cref="SodiumChainMirrorLadderClaim.TwiceCentre(System.Collections.Generic.IReadOnlyList{QuadrupolarRates}, int)"/>).</para>
///
/// <para>Typed home <see cref="SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumIsingChainWitness : IInspectable
{
    private static readonly SpinSpace Spin32 = SpinSpace.Of(3);

    /// <summary>A Hamiltonian of Z strings on one or two bits: α per bit (bit 2k + a is bit a of nucleus k, a = 0 the first),
    /// β per pair of bits, rates per nucleus; optionally one longer Z string, the control; and, for unequal up and down rates,
    /// the rates of the lowering jumps T₂,₋₁ and T₂,₋₂ per nucleus, J₁ and J₂ of <see cref="Rates"/> then being those of the
    /// raising ones.</summary>
    public sealed record ZStrings(int N, BigRational[] Alpha, IReadOnlyDictionary<(int, int), BigRational> Beta,
        (long J0, long J1, long J2)[] Rates, int[]? LongerBits = null, BigRational? LongerCoefficient = null,
        (long J1, long J2)[]? Lowering = null)
    {
        /// <summary>Nucleus k's rates, the lowering ones included where they are given.</summary>
        public QuadrupolarRates RatesOf(int k) => Lowering is null
            ? new QuadrupolarRates(Rates[k].J0, Rates[k].J1, Rates[k].J2)
            : new QuadrupolarRates(Rates[k].J0, Rates[k].J1, Rates[k].J2) { J1Lowering = Lowering[k].J1, J2Lowering = Lowering[k].J2 };
    }

    /// <summary>One reading of the identity on every cell, the form and its control, and the ladder off the generator's trace:
    /// the blocks whose mean eigenvalue misses their rung, and those whose mean eigenvalue sits on the neighbouring rung instead (the control).</summary>
    public sealed record IdentityReading(string Label, int N, int Cells, int EntriesThatDiffer, int ControlEntriesThatDiffer,
        int Blocks, int BlocksOffTheirRung, int BlocksOnTheNeighbouringRung, int ArrowControlEntriesThatDiffer = 0)
    {
        public bool IdentityHolds => EntriesThatDiffer == 0 && ControlEntriesThatDiffer > 0;
        public bool LadderHolds => Blocks > 0 && BlocksOffTheirRung == 0 && BlocksOnTheNeighbouringRung == 0;
    }

    public SodiumIsingChainWitness()
    {
        var draw = new DeterministicRationals(20261211);
        var readings = new List<IdentityReading>();
        ZStrings? two = null;
        foreach (int n in new[] { 1, 2, 3 })
        {
            var s = RandomZStrings(n, draw);
            if (n == 2) two = s;
            readings.Add(ReadIdentity($"a Z term on every bit and every pair of bits, n = {n}", s, Build(s)));
        }
        foreach (var (name, bonds) in new[] { ("chain of three", new[] { (0, 1), (1, 2) }), ("triangle", new[] { (0, 1), (1, 2), (0, 2) }) })
        {
            var (strings, cells) = Physical(3, bonds, draw);
            readings.Add(ReadIdentity($"the physical Hamiltonian on the {name}", strings, cells));
        }
        Identity = readings;

        var longer = two! with { LongerBits = new[] { 0, 2, 3 }, LongerCoefficient = new BigRational(5, 3) };
        ThreeBitStringBreaksTheForm = NotASumOverTheBits(Build(longer), 2);
        TwoBitStringsKeepTheForm = !NotASumOverTheBits(Build(two!), 2);

        // where it ends: two nuclei
        var (_, isingCells) = Physical(2, new[] { (0, 1) }, draw);
        IsingMoves = MovedBits(isingCells);
        var quiet = new[] { GaussianRationalMatrix.Zero(16), GaussianRationalMatrix.Zero(16) };
        var b = new BigRational(-3, 7);
        CentralFlipFlopMoves = MovedBits(new CoupledSpinCells(Spin32, quiet,
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, b, new[] { 2 }) }));
        EqualTruncationMoves = MovedBits(new CoupledSpinCells(Spin32, quiet,
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, b) }, secularSplittings: new BigRational[] { 1, 1 }));
        FullFlipFlopMoves = MovedBits(new CoupledSpinCells(Spin32, quiet,
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, b) }));
        var full = FullCoupling(draw);
        (FullCouplingCrossesTotalOrders, FullCouplingMixesBitOrders) = Orders(full);

        // unequal up and down rates: the raising and the lowering jump of each pair at rates of their own, per nucleus
        var unequal = new List<IdentityReading>();
        foreach (int n in new[] { 1, 2, 3 })
        {
            var s = RandomZStrings(n, draw);
            long Other(long r) { long x = draw.Next(1, 15); return x == r ? x + 1 : x; }
            s = s with { Lowering = s.Rates.Select(r => (Other(r.J1), Other(r.J2))).ToArray() };
            unequal.Add(ReadIdentity($"unequal up and down rates, a Z term on every bit and every pair of bits, n = {n}", s, Build(s)));
        }
        UnequalRates = unequal;
    }

    public IReadOnlyList<IdentityReading> Identity { get; }

    /// <summary>The identity and each block's mean eigenvalue on its rung at unequal up and down rates, every pair's two jumps at rates of
    /// their own, one drawn set per number of nuclei.</summary>
    public IReadOnlyList<IdentityReading> UnequalRates { get; }
    public bool ThreeBitStringBreaksTheForm { get; }
    public bool TwoBitStringsKeepTheForm { get; }
    public IReadOnlyList<int> IsingMoves { get; }
    public IReadOnlyList<int> CentralFlipFlopMoves { get; }
    public IReadOnlyList<int> EqualTruncationMoves { get; }
    public IReadOnlyList<int> FullFlipFlopMoves { get; }
    public bool FullCouplingCrossesTotalOrders { get; }
    public bool FullCouplingMixesBitOrders { get; }

    public bool IdentityHolds => Identity.Count == 5 && Identity.All(r => r.IdentityHolds);
    public bool LadderHolds => Identity.Count == 5 && Identity.All(r => r.LadderHolds);
    public bool LongerStringControlHolds => ThreeBitStringBreaksTheForm && TwoBitStringsKeepTheForm;
    public bool WhereItEndsHolds =>
        IsingMoves.SequenceEqual(new[] { 1 })
        && new[] { CentralFlipFlopMoves, EqualTruncationMoves, FullFlipFlopMoves }.All(m => m.Count > 0 && m.Min() >= 2)
        && !FullCouplingCrossesTotalOrders && FullCouplingMixesBitOrders;
    public bool UnequalRatesHold => UnequalRates.Count == 3 && UnequalRates.All(r => r.IdentityHolds && r.LadderHolds && r.ArrowControlEntriesThatDiffer > 0);
    public bool Holds => IdentityHolds && LadderHolds && LongerStringControlHolds && WhereItEndsHolds && UnequalRatesHold;

    // ===== the building blocks =====

    private static int Bit(int level, int a) => a == 0 ? level >> 1 : level & 1;
    private static int Z(int level, int a) => 1 - 2 * Bit(level, a);

    /// <summary>The generator of a Z-string Hamiltonian: one-site energies from the α of a nucleus's bits and the β between
    /// them, two-site energies from the β across nuclei, the one-site dissipator of each nucleus from Core.</summary>
    public static CoupledSpinCells Build(ZStrings s)
    {
        ArgumentNullException.ThrowIfNull(s);
        var gens = Enumerable.Range(0, s.N)
            .Select(k => new QuadrupolarGenerator(Spin32, s.RatesOf(k), SecularHamiltonian.None).Gauged())
            .ToArray();
        BigRational Beta(int a, int b) => s.Beta.TryGetValue((Math.Min(a, b), Math.Max(a, b)), out var v) ? v : BigRational.Zero;
        var siteTerms = Enumerable.Range(0, s.N).Select(k => new CoupledSpinCells.SiteTerm(k,
            Enumerable.Range(0, 4).Select(l => s.Alpha[2 * k] * Z(l, 0) + s.Alpha[2 * k + 1] * Z(l, 1) + Beta(2 * k, 2 * k + 1) * Z(l, 0) * Z(l, 1)).ToArray())).ToList();
        var bonds = new List<CoupledSpinCells.DiagonalBond>();
        for (int k = 0; k < s.N; k++)
            for (int k2 = k + 1; k2 < s.N; k2++)
            {
                var t = new BigRational[4, 4];
                for (int l = 0; l < 4; l++)
                    for (int l2 = 0; l2 < 4; l2++)
                    {
                        var e = BigRational.Zero;
                        for (int a = 0; a < 2; a++)
                            for (int b = 0; b < 2; b++) e += Beta(2 * k + a, 2 * k2 + b) * Z(l, a) * Z(l2, b);
                        t[l, l2] = e;
                    }
                bonds.Add(new CoupledSpinCells.DiagonalBond(k, k2, t));
            }
        if (s.LongerBits is { } bits && s.LongerCoefficient is { } gamma)
        {
            // a Z string across two nuclei, its bits read by nucleus: those of the first nucleus and those of the second
            var nuclei = bits.Select(x => x / 2).Distinct().OrderBy(x => x).ToArray();
            if (nuclei.Length != 2) throw new ArgumentException("the longer string spans exactly two nuclei.");
            var t = new BigRational[4, 4];
            for (int l = 0; l < 4; l++)
                for (int l2 = 0; l2 < 4; l2++)
                {
                    int sign = 1;
                    foreach (int x in bits) sign *= Z(x / 2 == nuclei[0] ? l : l2, x % 2);
                    t[l, l2] = gamma * sign;
                }
            bonds.Add(new CoupledSpinCells.DiagonalBond(nuclei[0], nuclei[1], t));
        }
        return new CoupledSpinCells(Spin32, gens, siteTerms, bonds);
    }

    /// <summary>The physical Hamiltonian Σ_k (q_k·ZZ_k + ω_k·I_z,k) + Σ d·I_z ⊗ I_z with rates per nucleus, built the other
    /// way (Core's secular Hamiltonian and Ising bonds), and the same Hamiltonian read as Z strings for the form: I_z = Z₁ + Z₂/2.</summary>
    private static (ZStrings Strings, CoupledSpinCells Cells) Physical(int n, (int A, int B)[] bonds, DeterministicRationals draw)
    {
        var rates = Enumerable.Range(0, n).Select(_ => (draw.Next(1, 12), draw.Next(1, 12), draw.Next(1, 12))).ToArray();
        var q = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 7)).ToArray();
        var w = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 9)).ToArray();
        var d = bonds.Select(_ => draw.NonZero(20, 5)).ToArray();
        var gens = Enumerable.Range(0, n)
            .Select(k => new QuadrupolarGenerator(Spin32, new QuadrupolarRates(rates[k].Item1, rates[k].Item2, rates[k].Item3), SecularHamiltonian.Of(q[k], w[k])).Gauged())
            .ToArray();
        var ising = bonds.Select((b, e) => CoupledSpinCells.DiagonalBond.Ising(Spin32, b.A, b.B, d[e])).ToArray();
        var cells = new CoupledSpinCells(Spin32, gens, diagonalBonds: ising);

        var alpha = new BigRational[2 * n];
        var beta = new Dictionary<(int, int), BigRational>();
        for (int k = 0; k < n; k++)
        {
            alpha[2 * k] = w[k];
            alpha[2 * k + 1] = w[k] / 2;
            beta[(2 * k, 2 * k + 1)] = q[k];
        }
        var weight = new[] { BigRational.One, new BigRational(1, 2) };
        for (int e = 0; e < bonds.Length; e++)
            for (int a = 0; a < 2; a++)
                for (int b = 0; b < 2; b++)
                {
                    int x = 2 * bonds[e].A + a, y = 2 * bonds[e].B + b;
                    var key = (Math.Min(x, y), Math.Max(x, y));
                    beta[key] = (beta.TryGetValue(key, out var v) ? v : BigRational.Zero) + d[e] * weight[a] * weight[b];
                }
        return (new ZStrings(n, alpha, beta, rates.Select(r => ((long)r.Item1, (long)r.Item2, (long)r.Item3)).ToArray()), cells);
    }

    /// <summary>The letters of a cell: per bit whether it is coherent, its sign (+1 on |0⟩⟨1|, −1 on |1⟩⟨0|) or its value.</summary>
    private static (bool[] Coherent, int[] Sign, int[] Value) Letters(CoupledSpinCells c, Cell cell)
    {
        int bits = 2 * c.Sites;
        var coh = new bool[bits];
        var sign = new int[bits];
        var val = new int[bits];
        for (int k = 0; k < c.Sites; k++)
        {
            int lu = c.LevelOf(cell.Ket, k), lv = c.LevelOf(cell.Bra, k);
            for (int a = 0; a < 2; a++)
            {
                int x = Bit(lu, a), y = Bit(lv, a), i = 2 * k + a;
                if (x != y) { coh[i] = true; sign[i] = x == 0 ? 1 : -1; }
                else val[i] = x;
            }
        }
        return (coh, sign, val);
    }

    /// <summary>The coherence letters' share of the constant and, for each bit in a population letter, the rates at which its
    /// populations |0⟩⟨0| and |1⟩⟨1| are left, 3r₋q and 3r₊q (the lowering and the raising jump of the pair on that bit, q = 2
    /// on a first bit, 1 on a second), and the sign of the sandwich that carries one into the other: −1 on a second bit under a
    /// coherent first, where the pair's Z on the first bit meets a coherence letter. At equal rates the two are 3J_q, and in the
    /// letters the heights are 0 and 6J_q, the other way round under the dressing.</summary>
    private static (BigRational Const, Dictionary<int, (BigRational Down, BigRational Up, int Sign)> Bits) Heights(
        Func<int, QuadrupolarRates> ratesOf, int n, bool[] coh, bool dressed)
    {
        var c = BigRational.Zero;
        var h = new Dictionary<int, (BigRational, BigRational, int)>();
        for (int k = 0; k < n; k++)
        {
            var r = ratesOf(k);
            BigRational Mean(int q) => 3 * (r.ByOrder(q) + r.ByOrder(-q)) / 2;
            bool c1 = coh[2 * k], c2 = coh[2 * k + 1];
            if (c1 != c2) c += 3 * r.J0;
            if (c1) c += Mean(2); else h[2 * k] = (3 * r.ByOrder(-2), 3 * r.ByOrder(2), 1);
            if (c2) c += Mean(1); else h[2 * k + 1] = (3 * r.ByOrder(-1), 3 * r.ByOrder(1), c1 && dressed ? -1 : 1);
        }
        return (c, h);
    }

    /// <summary>The page's form applied to one cell, in the cells.</summary>
    private static Dictionary<Cell, GaussianRational> Predicted(CoupledSpinCells c, ZStrings s, Cell cell, bool dressed, bool arrow = true)
    {
        var (coh, sign, val) = Letters(c, cell);
        var (constant, raw) = Heights(s.RatesOf, s.N, coh, dressed);
        var heights = arrow ? raw : raw.ToDictionary(e => e.Key, e => ((e.Value.Down + e.Value.Up) / 2, (e.Value.Down + e.Value.Up) / 2, e.Value.Sign));
        BigRational Beta(int a, int b) => s.Beta.TryGetValue((Math.Min(a, b), Math.Max(a, b)), out var v) ? v : BigRational.Zero;
        var diag = (GaussianRational)(-constant);
        for (int a = 0; a < coh.Length; a++)
            if (coh[a]) diag += -GaussianRational.I * (2 * s.Alpha[a] * sign[a]);
        var image = new Dictionary<Cell, GaussianRational>();
        foreach (var (b, (down, up, flipSign)) in heights)
        {
            var shift = BigRational.Zero;
            for (int a = 0; a < coh.Length; a++)
                if (coh[a]) shift += 2 * Beta(a, b) * sign[a];
            diag += val[b] == 0 ? -down - GaussianRational.I * shift : -up + GaussianRational.I * shift;
            var off = flipSign * (val[b] == 0 ? down : up);
            if (!off.IsZero) image[FlipBit(c, cell, b)] = off;
        }
        if (!diag.IsZero) image[cell] = diag;
        return image;
    }

    /// <summary>The cell with bit b (bit b % 2 of nucleus b / 2) flipped on both sides.</summary>
    private static Cell FlipBit(CoupledSpinCells c, Cell cell, int bit)
    {
        int k = bit / 2, mask = bit % 2 == 0 ? 2 : 1, p = 1;
        for (int s = k + 1; s < c.Sites; s++) p *= c.Levels;
        int lu = c.LevelOf(cell.Ket, k), lv = c.LevelOf(cell.Bra, k);
        return new Cell(cell.Ket + ((lu ^ mask) - lu) * p, cell.Bra + ((lv ^ mask) - lv) * p);
    }

    private static int Differing(IReadOnlyDictionary<Cell, GaussianRational> a, IReadOnlyDictionary<Cell, GaussianRational> b) =>
        a.Keys.Union(b.Keys).Count(k => (a.TryGetValue(k, out var x) ? x : GaussianRational.Zero) != (b.TryGetValue(k, out var y) ? y : GaussianRational.Zero));

    /// <summary>The identity on every cell against the form and its control, and on the way the real part of L's trace over
    /// each block's cells (a block: the letters s₊, s₋ or a population on every bit) against −s_B times their number.</summary>
    private static IdentityReading ReadIdentity(string label, ZStrings s, CoupledSpinCells cells)
    {
        int differ = 0, control = 0, arrowControl = 0, count = 0;
        var trace = new Dictionary<int, (BigRational Sum, int Count, int Bright)>();
        for (int ket = 0; ket < cells.StateCount; ket++)
            for (int bra = 0; bra < cells.StateCount; bra++)
            {
                var cell = new Cell(ket, bra);
                var image = cells.Apply(cell);
                differ += Differing(image, Predicted(cells, s, cell, dressed: true));
                control += Differing(image, Predicted(cells, s, cell, dressed: false));
                if (s.Lowering is not null) arrowControl += Differing(image, Predicted(cells, s, cell, dressed: true, arrow: false));
                count++;

                var (coh, sign, _) = Letters(cells, cell);
                int key = 0, bright = 0;
                for (int i = coh.Length - 1; i >= 0; i--) key = 3 * key + (coh[i] ? (sign[i] > 0 ? 1 : 2) : 0);
                for (int k = 0; k < s.N; k++) if (coh[2 * k] != coh[2 * k + 1]) bright |= 1 << k;
                var diagonal = image.TryGetValue(cell, out var v) ? v.Re : BigRational.Zero;
                trace[key] = trace.TryGetValue(key, out var t) ? (t.Sum + diagonal, t.Count + 1, bright) : (diagonal, 1, bright);
            }
        int off = 0, neighbour = 0;
        var rates = Enumerable.Range(0, s.N).Select(s.RatesOf).ToArray();
        foreach (var (sum, n, bright) in trace.Values)
        {
            if (2 * sum != -SodiumChainMirrorLadderClaim.TwiceCentre(rates, bright) * n) off++;
            if (2 * sum == -SodiumChainMirrorLadderClaim.TwiceCentre(rates, bright ^ 1) * n) neighbour++;
        }
        return new IdentityReading(label, s.N, count, differ, control, trace.Count, off, neighbour, arrowControl);
    }

    /// <summary>Whether some cell's diagonal entry is not a sum over its population bits: d(x) − d(x^b) − d(x^c) + d(x^bc) ≠ 0
    /// for two bits b, c in a population letter.</summary>
    private static bool NotASumOverTheBits(CoupledSpinCells c, int n)
    {
        GaussianRational D(Cell cell) => c.Apply(cell).TryGetValue(cell, out var v) ? v : GaussianRational.Zero;
        for (int ket = 0; ket < c.StateCount; ket++)
            for (int bra = 0; bra < c.StateCount; bra++)
            {
                var cell = new Cell(ket, bra);
                var (coh, _, _) = Letters(c, cell);
                for (int b = 0; b < 2 * n; b++)
                    for (int b2 = b + 1; b2 < 2 * n; b2++)
                    {
                        if (coh[b] || coh[b2]) continue;
                        var second = D(cell) - D(FlipBit(c, cell, b)) - D(FlipBit(c, cell, b2)) + D(FlipBit(c, FlipBit(c, cell, b), b2));
                        if (!second.IsZero) return true;
                    }
            }
        return false;
    }

    /// <summary>The distinct numbers of bits whose (ket, bra) letters change in an off-diagonal entry, over every cell.</summary>
    private static IReadOnlyList<int> MovedBits(CoupledSpinCells c)
    {
        var counts = new SortedSet<int>();
        for (int ket = 0; ket < c.StateCount; ket++)
            for (int bra = 0; bra < c.StateCount; bra++)
            {
                var cell = new Cell(ket, bra);
                foreach (var target in c.Apply(cell).Keys)
                {
                    if (target == cell) continue;
                    int moved = 0;
                    for (int k = 0; k < c.Sites; k++)
                        for (int a = 0; a < 2; a++)
                            if (Bit(c.LevelOf(cell.Ket, k), a) != Bit(c.LevelOf(target.Ket, k), a)
                                || Bit(c.LevelOf(cell.Bra, k), a) != Bit(c.LevelOf(target.Bra, k), a)) moved++;
                    counts.Add(moved);
                }
            }
        return counts.ToArray();
    }

    /// <summary>The secular dipolar coupling d(3I_zI_z − I·I) of two nuclei, a = 2d and b = −d/2, with their relaxation,
    /// splittings and offsets.</summary>
    private static CoupledSpinCells FullCoupling(DeterministicRationals draw)
    {
        var d = draw.NonZero(20, 7);
        var gens = new[]
        {
            new QuadrupolarGenerator(Spin32, new QuadrupolarRates(3, 5, 2), SecularHamiltonian.Of(draw.NonZero(20, 7), draw.NonZero(20, 9))).Gauged(),
            new QuadrupolarGenerator(Spin32, new QuadrupolarRates(4, 1, 6), SecularHamiltonian.Of(draw.NonZero(20, 7), draw.NonZero(20, 9))).Gauged(),
        };
        return new CoupledSpinCells(Spin32, gens,
            diagonalBonds: new[] { CoupledSpinCells.DiagonalBond.Ising(Spin32, 0, 1, 2 * d) },
            flipFlops: new[] { new CoupledSpinCells.FlipFlop(0, 1, -d / 2) });
    }

    /// <summary>Whether an entry joins two different total orders (it must not), and whether one joins two different
    /// patterns of the bits' own orders.</summary>
    private static (bool CrossesTotal, bool MixesBits) Orders(CoupledSpinCells c)
    {
        bool crosses = false, mixes = false;
        int[] BitOrders(Cell cell)
        {
            var o = new int[2 * c.Sites];
            for (int k = 0; k < c.Sites; k++)
                for (int a = 0; a < 2; a++) o[2 * k + a] = Bit(c.LevelOf(cell.Bra, k), a) - Bit(c.LevelOf(cell.Ket, k), a);
            return o;
        }
        for (int ket = 0; ket < c.StateCount; ket++)
            for (int bra = 0; bra < c.StateCount; bra++)
            {
                var cell = new Cell(ket, bra);
                foreach (var target in c.Apply(cell).Keys)
                {
                    if (c.Order(target) != c.Order(cell)) crosses = true;
                    if (!BitOrders(target).SequenceEqual(BitOrders(cell))) mixes = true;
                }
            }
        return (crosses, mixes);
    }

    private static ZStrings RandomZStrings(int n, DeterministicRationals d)
    {
        var rates = Enumerable.Range(0, n).Select(_ => (d.Next(1, 15), d.Next(1, 15), d.Next(1, 15))).ToArray();
        var alpha = Enumerable.Range(0, 2 * n).Select(_ => d.NonZero(30, 11)).ToArray();
        var beta = new Dictionary<(int, int), BigRational>();
        for (int a = 0; a < 2 * n; a++)
            for (int b = a + 1; b < 2 * n; b++) beta[(a, b)] = d.NonZero(30, 7);
        return new ZStrings(n, alpha, beta, rates.Select(r => ((long)r.Item1, (long)r.Item2, (long)r.Item3)).ToArray());
    }

    // ===== IInspectable =====

    public string DisplayName => "SodiumIsingChainWitness (the Ising coupling: one 2 × 2 for each bit)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    private static string Show(IReadOnlyList<int> moves) => moves.Count == 0 ? "none" : string.Join(", ", moves);

    public string Summary =>
        $"n spins 3/2 in Souza et al.'s labelling under Z strings on one or two bits, exact over ℚ(i), the cells acted on one at a time (CoupledSpinCells over Core's " +
        $"T₂ₘ generator): L {Verdict(IdentityHolds, "is a constant plus one 2 × 2 per bit in a population letter on every cell", "is NOT the one-bit form")} " +
        $"at one, two and three nuclei with a Z term on every bit and every pair of bits, and for the physical Hamiltonian on the chain and the triangle; " +
        $"the real part of L's trace over each block {Verdict(LadderHolds, "is −s_B times its size (the first nucleus's other rung, 3J₀ of that nucleus away, missed)", "does NOT sit on −s_B")}; " +
        $"a three-bit string {Verdict(LongerStringControlHolds, "breaks the form", "does NOT break the form as read")}; flip-flops " +
        $"{Verdict(WhereItEndsHolds, "move at least two bits, the full coupling keeping the total order and mixing the bits' orders", "do NOT end it as stated")}; " +
        $"at unequal up and down rates the form {Verdict(UnequalRatesHold, "holds with each population bit's two cells left at the rates of its pair's lowering and raising jump, the real part of each block's mean eigenvalue still on −s_B", "does NOT hold as read")}.";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode(
                displayName: "the gate: a constant plus one 2 × 2 for each bit",
                summary: string.Join("; ", Identity.Select(r =>
                             $"{r.Label}: {r.Cells} cells, entries that differ {r.EntriesThatDiffer}, the control without the second bit's dressing {r.ControlEntriesThatDiffer}")) +
                         $" ({Verdict(IdentityHolds, "the form on every cell", "NOT the form")}).",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the ladder read whole",
                summary: string.Join("; ", Identity.Select(r =>
                             $"{r.Label}: {r.Blocks} blocks, the real part of L's trace off −s_B times the block's size on {r.BlocksOffTheirRung}, " +
                             $"on the rung of the first nucleus's other brightness instead on {r.BlocksOnTheNeighbouringRung}")) +
                         $" ({Verdict(LadderHolds, "every block centred on its rung", "a block OFF its rung")}, −s_B read off SodiumChainMirrorLadderClaim.TwiceCentre).",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "unequal up and down rates: the arrow",
                summary: "each pair's raising and lowering jump at rates of their own, per nucleus; in the cells a population bit's |0⟩⟨0| is left at 3r₋q " +
                         "and |1⟩⟨1| at 3r₊q (q = 2 on a first bit, 1 on a second), each into the other, with the sign −1 on a second bit under a coherent first; " +
                         "in the letters an arrow 3(r₊q − r₋q) from the letter that costs nothing into the one that costs: " +
                         string.Join("; ", UnequalRates.Select(r =>
                             $"n = {r.N}: {r.Cells} cells, entries that differ {r.EntriesThatDiffer} (control without the dressing {r.ControlEntriesThatDiffer}, " +
                             $"without the arrow {r.ArrowControlEntriesThatDiffer}), {r.Blocks} blocks, real part of the mean eigenvalue off −s_B on {r.BlocksOffTheirRung}")) +
                         $" ({Verdict(UnequalRatesHold, "the form at the drawn rates, the real part of each block's mean eigenvalue on its rung", "NOT the form")}; −s_B with each pair at the mean of its two rates).",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "where it ends",
                summary: $"a Z string on three bits (on the first bit of the first nucleus and both bits of the second, bits 0, 2 and 3) " +
                         $"{Verdict(ThreeBitStringBreaksTheForm, "makes a diagonal that is not a sum over the bits", "does NOT break the sum")}, " +
                         $"the two-bit strings {Verdict(TwoBitStringsKeepTheForm, "do not", "DO")}; bits moved in one off-diagonal entry: the Ising generator {Show(IsingMoves)}, " +
                         $"the central-transition flip-flop {Show(CentralFlipFlopMoves)}, the equal-splitting truncation {Show(EqualTruncationMoves)}, the full flip-flop {Show(FullFlipFlopMoves)}; " +
                         $"the full coupling {Verdict(!FullCouplingCrossesTotalOrders, "keeps the total coherence order exactly", "CROSSES total orders")} and " +
                         $"{Verdict(FullCouplingMixesBitOrders, "mixes the bits' own orders", "does NOT mix the bits' orders")}.",
                provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
