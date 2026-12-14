using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Quadrupolar;
using RCPsiSquared.Core.Symmetry;
using Cell = RCPsiSquared.Core.Quadrupolar.CoupledSpinCells.Cell;
using GM = RCPsiSquared.Core.Numerics.GaussianRationalMatrix;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The sodium chain's mirror at unequal up and down rates, live (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>, section
/// "Unequal up and down rates"), a child of <see cref="SodiumChainWitness"/> that does not depend on its user point. Every
/// jump T₂ₘ at a rate of its own, r₊q and r₋q for the raising and the lowering jump of the pair q = 1, 2, J₀ for T₂₀, per
/// nucleus; H real and commuting with Q = ⊗_k ZZ_k (offsets, splittings, Ising couplings, and for the transpose after S_XY
/// every Z string of odd length); S(ρ) = Q·ρᵀ.
///
/// <para>What is read, exactly over ℚ(i), at one and two nuclei with every rate drawn on its own: the price as an operator,
/// S·L·S⁻¹ = −L + 2·L_{J₀} − {K, ·}, K the diagonal of the levels' escape rates summed over the nuclei
/// (<see cref="SodiumChainMirrorLadderClaim.EscapeRates"/>), beside its control (a number price, 2·mean K, misses); the
/// same map read with the chain at the exchanged rates, S·L·S⁻¹ = −L_H − D(−J₀; r̃)† − c with r̃ every pair's two rates
/// exchanged and c = 3·Σ_k Σ_q (r₊q + r₋q), beside its controls (the exchange alone, the adjoint alone); the escape rates
/// read off the generator (the diagonal of −L on the population |m⟩⟨m| of one nucleus); F137's S_XY, the spin flip F (m ↦ −m, X on every
/// bit) composed with S_IZ: S_XY·L·S_XY⁻¹ = −L(−J₀; F·H·F)† − c, the rates kept and every term of H odd under the flip
/// (among the Z strings those of odd length) reversed, read with offsets per nucleus beside its control (the offsets kept); the
/// transpose after S_XY, M(ρ) = (S_XY(ρ))ᵀ = (−1)^n·F(S(ρ)), the spin flip after S: M·L·M⁻¹ = −L(−J₀; H)† − c, the rates
/// and H kept, for an H that commutes with Q and has F·Hᵀ·F = −H, read with every Z string of odd length (a lone Z on each
/// bit, and at two nuclei the four strings on three bits) beside its controls (a splitting added, against that model's own
/// form; S_XY's target; at two nuclei the strings on three bits reversed in the target); and that the gauged one-site generator is the
/// physical one at unequal rates too, so that the transpose S takes is the physical one. The cells are acted on one at a
/// time through Core's <see cref="CoupledSpinCells"/>, the one-site generators Core's <see cref="QuadrupolarGenerator"/>
/// built from the rank-2 tensors; a different road from the page's verifier
/// (<c>simulations/sodium_chain_unequal_rates.py</c>, from the spin matrices and the letters it checks against them), which
/// also reads S_IZ, under a real H and one that is not, the transpose after S_XY on its parts and, for a real diagonal H, its
/// pieces, with two members that are not diagonal, one real (XX⊗ZI) and one not (YX⊗ZI), beside a control with terms of both
/// kinds, the spectra by coherence order and bright set, the page's form on pieces and
/// whole parts with controls odd under the flip, the parent page's form within one order against its sufficient condition, no
/// shifted population bit with an arrow, the equal-splitting truncation's flip-flop under the price form, and the 2 × 2 symbolically. The factorizations at unequal
/// rates are read in <see cref="SodiumIsingChainWitness"/> and <see cref="SodiumTopOrdersWitness"/>; the turns about Z on
/// single bits in the child <see cref="SodiumZTurnsWitness"/>, the sharp subspaces under the full coupling in the child
/// <see cref="SodiumSharpSubspacesWitness"/>.</para>
///
/// <para>Typed home <see cref="SodiumChainMirrorLadderClaim"/>.</para></summary>
public sealed class SodiumUnequalRatesWitness : IInspectable
{
    private static readonly SpinSpace Spin32 = SpinSpace.Of(3);
    private static readonly int[] Ladders = { 1, -1, 2, -2 };
    private static readonly int[] ZZ = { 1, -1, -1, 1 };

    /// <summary>One reading of the two forms of the map at n nuclei.</summary>
    public sealed record LemmaReading(int N, int Cells, int PriceEntriesOff, int NumberPriceEntriesOff,
        int ReversedEntriesOff, int ExchangeAloneEntriesOff, int AdjointAloneEntriesOff, BigRational C)
    {
        public bool PriceHolds => PriceEntriesOff == 0 && NumberPriceEntriesOff > 0;
        public bool ReversedHolds => ReversedEntriesOff == 0 && ExchangeAloneEntriesOff > 0 && AdjointAloneEntriesOff > 0;
    }

    /// <summary>One reading of F137's S_XY on the bits at n nuclei: S_XY·L·S_XY⁻¹ = −L(−J₀; F·H·F)† − c, the rates kept and
    /// the offsets reversed (F reverses every term of H odd under the flip), beside its control (the offsets kept).</summary>
    public sealed record FlipReading(int N, int Cells, int EntriesOff, int OffsetsKeptEntriesOff, BigRational C)
    {
        public bool Holds => EntriesOff == 0 && OffsetsKeptEntriesOff > 0;
    }

    /// <summary>One reading of the transpose after S_XY at n nuclei, M(ρ) = (S_XY(ρ))ᵀ: M·L·M⁻¹ = −L(−J₀; H)† − c, the rates
    /// and H kept, for H a sum of the real diagonal members of the class F·Hᵀ·F = −H, every Z string of odd length (a lone Z
    /// on each bit with a coefficient of its own, and at two nuclei the four strings on three bits), beside its controls: a
    /// splitting added on every nucleus, a term even under the flip, read against the changed model's own
    /// −L(−J₀; H)† − c; S_XY's own target, −L(−J₀; F·H·F)† − c, which here has H reversed; and at two nuclei the target with
    /// the strings on three bits alone reversed, which differs from the true one through them alone.</summary>
    public sealed record TransposedFlipReading(int N, int Cells, int EntriesOff, int EvenTermEntriesOff,
        int SxyTargetEntriesOff, int? ThreeBitReversedEntriesOff, BigRational C)
    {
        public bool Holds => EntriesOff == 0 && EvenTermEntriesOff > 0 && SxyTargetEntriesOff > 0 &&
                             (N == 1 ? ThreeBitReversedEntriesOff is null : ThreeBitReversedEntriesOff > 0);
    }

    public SodiumUnequalRatesWitness()
    {
        var draw = new DeterministicRationals(20261213);
        Readings = new[] { 1, 2 }.Select(n => ReadLemma(n, draw)).ToArray();
        Flips = new[] { 1, 2 }.Select(n => ReadFlip(n, draw)).ToArray();
        TransposedFlips = new[] { 1, 2 }.Select(n => ReadTransposedFlip(n, draw)).ToArray();

        var r = Directed(new BigRational(5), new BigRational(7), new BigRational(2), new BigRational(11), new BigRational(4));
        var h = SecularHamiltonian.Of(new BigRational(-9, 7), new BigRational(4, 5));
        var gen = new QuadrupolarGenerator(Spin32, r, h);
        GaugedIsPhysical = GM.AreEqual(gen.Gauged(), gen.Physical());
        var d = new QuadrupolarGenerator(Spin32, r, SecularHamiltonian.None).Gauged();
        var escape = SodiumChainMirrorLadderClaim.EscapeRates(r);
        EscapeRatesReadOffTheGenerator = Enumerable.Range(0, 4).All(m => d[5 * m, 5 * m] == -(GaussianRational)escape[m]);
        EscapeRatesDiffer = escape.Distinct().Count() == 4;
    }

    public IReadOnlyList<LemmaReading> Readings { get; }

    /// <summary>F137's S_XY, the spin flip m ↦ −m on every nucleus composed with S_IZ, at one and two nuclei.</summary>
    public IReadOnlyList<FlipReading> Flips { get; }
    public bool FlipHolds => Flips.Count == 2 && Flips.All(x => x.Holds);

    /// <summary>The transpose after S_XY, M(ρ) = (S_XY(ρ))ᵀ, at one and two nuclei.</summary>
    public IReadOnlyList<TransposedFlipReading> TransposedFlips { get; }
    public bool TransposedFlipHolds => TransposedFlips.Count == 2 && TransposedFlips.All(x => x.Holds);
    public bool GaugedIsPhysical { get; }
    public bool EscapeRatesReadOffTheGenerator { get; }
    public bool EscapeRatesDiffer { get; }

    public bool PriceHolds => Readings.Count == 2 && Readings.All(x => x.PriceHolds);
    public bool ReversedHolds => Readings.Count == 2 && Readings.All(x => x.ReversedHolds);
    public bool Holds => PriceHolds && ReversedHolds && FlipHolds && TransposedFlipHolds && GaugedIsPhysical &&
                         EscapeRatesReadOffTheGenerator && EscapeRatesDiffer;

    private SodiumZTurnsWitness? _turns;
    private SodiumSharpSubspacesWitness? _sharp;

    /// <summary>Turns about Z on single bits widen both classes (built on first use).</summary>
    public SodiumZTurnsWitness Turns => _turns ??= new SodiumZTurnsWitness();

    /// <summary>The sharp subspaces under the full coupling (built on first use).</summary>
    public SodiumSharpSubspacesWitness SharpSubspaces => _sharp ??= new SodiumSharpSubspacesWitness();

    // ===== the building blocks =====

    private static QuadrupolarRates Directed(BigRational j0, BigRational up1, BigRational down1, BigRational up2, BigRational down2) =>
        new(j0, up1, up2) { J1Lowering = down1, J2Lowering = down2 };

    /// <summary>The same rates with every pair's two rates exchanged and J₀ reversed.</summary>
    private static QuadrupolarRates Exchanged(QuadrupolarRates r) =>
        Directed(-r.J0, r.ByOrder(-1), r.ByOrder(1), r.ByOrder(-2), r.ByOrder(2));

    private static CoupledSpinCells Cells(int n, IReadOnlyList<QuadrupolarRates> rates, BigRational[] q, BigRational[] w,
        BigRational[] ising, bool hamiltonian, bool dissipator)
    {
        var zero = new QuadrupolarRates(0, 0, 0);
        var gens = Enumerable.Range(0, n).Select(k => new QuadrupolarGenerator(Spin32, dissipator ? rates[k] : zero,
            hamiltonian ? SecularHamiltonian.Of(q[k], w[k]) : SecularHamiltonian.None).Gauged()).ToArray();
        var bonds = hamiltonian && n == 2
            ? new[] { CoupledSpinCells.DiagonalBond.Ising(Spin32, 0, 1, ising[0]) }
            : Array.Empty<CoupledSpinCells.DiagonalBond>();
        return new CoupledSpinCells(Spin32, gens, diagonalBonds: bonds);
    }

    private static LemmaReading ReadLemma(int n, DeterministicRationals draw)
    {
        var rates = Enumerable.Range(0, n).Select(_ => Directed(draw.Next(1, 15), draw.Next(1, 15), draw.Next(1, 15),
            draw.Next(1, 15), draw.Next(1, 15))).ToArray();
        // every pair's two rates apart: a draw that lands on equal rates moves its lowering rate by one
        rates = rates.Select(r => Directed(r.J0, r.ByOrder(1), r.ByOrder(-1) == r.ByOrder(1) ? r.ByOrder(-1) + 1 : r.ByOrder(-1),
            r.ByOrder(2), r.ByOrder(-2) == r.ByOrder(2) ? r.ByOrder(-2) + 1 : r.ByOrder(-2))).ToArray();
        var q = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 7)).ToArray();
        var w = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 9)).ToArray();
        var ising = new[] { draw.NonZero(20, 5) };
        var full = Cells(n, rates, q, w, ising, true, true);
        var hOnly = Cells(n, rates, q, w, ising, true, false);
        var exchanged = Cells(n, rates.Select(Exchanged).ToArray(), q, w, ising, false, true);
        var same = Cells(n, rates.Select(r => Directed(-r.J0, r.ByOrder(1), r.ByOrder(-1), r.ByOrder(2), r.ByOrder(-2))).ToArray(),
            q, w, ising, false, true);

        int d = full.StateCount;
        int Q(int state) { int s = 1; for (int k = 0; k < n; k++) s *= ZZ[full.LevelOf(state, k)]; return s; }
        var escape = rates.Select(SodiumChainMirrorLadderClaim.EscapeRates).ToArray();
        BigRational K(int state) { var s = BigRational.Zero; for (int k = 0; k < n; k++) s += escape[k][full.LevelOf(state, k)]; return s; }
        BigRational LJ0(Cell c)
        {
            var s = BigRational.Zero;
            for (int k = 0; k < n; k++)
                if (ZZ[full.LevelOf(c.Ket, k)] != ZZ[full.LevelOf(c.Bra, k)]) s -= 3 * rates[k].J0;
            return s;
        }
        var c = Enumerable.Range(0, n).Aggregate(BigRational.Zero, (s, k) => s + Ladders.Aggregate(BigRational.Zero, (t, m) => t + 3 * rates[k].ByOrder(m)));
        var meanK = Enumerable.Range(0, d).Aggregate(BigRational.Zero, (s, x) => s + K(x)) * 2 / d;

        // the rows of the dissipators at the exchanged rates (for the adjoint) and at the same rates (the control)
        var exchangedRows = RowsOf(exchanged);
        var sameRows = RowsOf(same);

        int price = 0, number = 0, reversed = 0, exchangeAlone = 0, adjointAlone = 0;
        for (int u = 0; u < d; u++)
            for (int v = 0; v < d; v++)
            {
                var cell = new Cell(u, v);
                // S·L·S⁻¹ on |u⟩⟨v|: S⁻¹|u⟩⟨v| = Q(u)·|v⟩⟨u|, S|x⟩⟨y| = Q(y)·|y⟩⟨x|
                var sls = new Dictionary<Cell, GaussianRational>();
                foreach (var (img, val) in full.Apply(new Cell(v, u)))
                    Add(sls, new Cell(img.Bra, img.Ket), val * (Q(u) * Q(img.Bra)));
                var l = full.Apply(cell);
                var lh = hOnly.Apply(cell);

                var a = Copy(sls); Merge(a, l, 1); Add(a, cell, -2 * LJ0(cell) + K(u) + K(v));
                price += NonZero(a);
                var b = Copy(sls); Merge(b, l, 1); Add(b, cell, -2 * LJ0(cell) + meanK);
                number += NonZero(b);

                var adj = exchangedRows.TryGetValue(cell, out var er)
                    ? er.ToDictionary(e => e.Key, e => e.Value.Conjugate) : new Dictionary<Cell, GaussianRational>();
                var rr = Copy(sls); Merge(rr, lh, 1); Merge(rr, adj, 1); Add(rr, cell, c);
                reversed += NonZero(rr);
                var ex = Copy(sls); Merge(ex, lh, 1); Merge(ex, exchanged.Apply(cell), 1); Add(ex, cell, c);
                exchangeAlone += NonZero(ex);
                var sameAdj = sameRows.TryGetValue(cell, out var sr)
                    ? sr.ToDictionary(e => e.Key, e => e.Value.Conjugate) : new Dictionary<Cell, GaussianRational>();
                var ad = Copy(sls); Merge(ad, lh, 1); Merge(ad, sameAdj, 1); Add(ad, cell, c);
                adjointAlone += NonZero(ad);
            }
        return new LemmaReading(n, d * d, price, number, reversed, exchangeAlone, adjointAlone, c);
    }

    /// <summary>S_XY(ρ) = X^⊗2n·ρ·Y^⊗2n carries |u⟩⟨v| to (−i)^(2n)·(−1)^(popcount v)·|ū⟩⟨v̄|, ū every bit of u flipped (every
    /// level m to −m), and is its own inverse; read against −L(−J₀; F·H·F)† − c, the rates kept and every offset reversed.</summary>
    private static FlipReading ReadFlip(int n, DeterministicRationals draw)
    {
        var rates = Enumerable.Range(0, n).Select(_ => Directed(draw.Next(1, 15), draw.Next(1, 15), draw.Next(15, 29),
            draw.Next(1, 15), draw.Next(15, 29))).ToArray();
        var q = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 7)).ToArray();
        var w = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 9)).ToArray();
        var ising = new[] { draw.NonZero(20, 5) };
        var full = Cells(n, rates, q, w, ising, true, true);
        var minusJ0 = rates.Select(r => Directed(-r.J0, r.ByOrder(1), r.ByOrder(-1), r.ByOrder(2), r.ByOrder(-2))).ToArray();
        var target = Cells(n, minusJ0, q, w.Select(x => -x).ToArray(), ising, true, true);
        var kept = Cells(n, minusJ0, q, w, ising, true, true);
        int d = full.StateCount;
        int Pop(int state) { int s = 0; for (int k = 0; k < n; k++) { int l = full.LevelOf(state, k); s += (l >> 1) + (l & 1); } return s; }
        var phase = (2 * n) % 4 == 0 ? GaussianRational.One : -GaussianRational.One;   // (−i)^(2n)
        GaussianRational Sign(int state) => Pop(state) % 2 == 0 ? phase : -phase;
        int Flip(int state) => d - 1 - state;
        var targetRows = RowsOf(target);
        var keptRows = RowsOf(kept);
        var c = Enumerable.Range(0, n).Aggregate(BigRational.Zero, (s, k) => s + Ladders.Aggregate(BigRational.Zero, (t, m) => t + 3 * rates[k].ByOrder(m)));
        int off = 0, keptOff = 0;
        for (int u = 0; u < d; u++)
            for (int v = 0; v < d; v++)
            {
                var cell = new Cell(u, v);
                // S_XY·L·S_XY on |u⟩⟨v|: S_XY|u⟩⟨v| = Sign(v)·|ū⟩⟨v̄|, then L, then S_XY again
                var sls = new Dictionary<Cell, GaussianRational>();
                foreach (var (img, val) in full.Apply(new Cell(Flip(u), Flip(v))))
                    Add(sls, new Cell(Flip(img.Ket), Flip(img.Bra)), val * Sign(v) * Sign(img.Bra));
                var a = Copy(sls);
                if (targetRows.TryGetValue(cell, out var tr)) foreach (var (col, val) in tr) Add(a, col, val.Conjugate);
                Add(a, cell, c);
                off += NonZero(a);
                var b = Copy(sls);
                if (keptRows.TryGetValue(cell, out var kr)) foreach (var (col, val) in kr) Add(b, col, val.Conjugate);
                Add(b, cell, c);
                keptOff += NonZero(b);
            }
        return new FlipReading(n, d * d, off, keptOff, c);
    }

    // Z on the first and on the second bit of a nucleus, by level 3/2, 1/2, −1/2, −3/2 (bits 00, 01, 10, 11)
    private static readonly int[] ZFirst = { 1, 1, -1, -1 };
    private static readonly int[] ZSecond = { 1, -1, 1, -1 };

    /// <summary>The cells of an H made of Z strings: a splitting q·ZZ on each nucleus (even under the flip), a lone Z on
    /// each bit, a·Z⊗I + b·I⊗Z, multiplied by loneSign, and at two nuclei the four strings on three bits,
    /// s₀·(Z⊗I)(Z⊗Z) + s₁·(Z⊗Z)(I⊗Z) + s₂·(Z⊗Z)(Z⊗I) + s₃·(I⊗Z)(Z⊗Z), multiplied by stringSign.</summary>
    private static CoupledSpinCells ZStringCells(int n, IReadOnlyList<QuadrupolarRates> rates, BigRational[] q,
        BigRational[] a, BigRational[] b, BigRational[] s, int loneSign, int stringSign)
    {
        var gens = Enumerable.Range(0, n).Select(k => new QuadrupolarGenerator(Spin32, rates[k],
            SecularHamiltonian.Of(q[k], BigRational.Zero)).Gauged()).ToArray();
        var terms = Enumerable.Range(0, n).Select(k => new CoupledSpinCells.SiteTerm(k,
            Enumerable.Range(0, 4).Select(l => loneSign * (a[k] * ZFirst[l] + b[k] * ZSecond[l])).ToArray())).ToArray();
        var bonds = Array.Empty<CoupledSpinCells.DiagonalBond>();
        if (n == 2)
        {
            var e = new BigRational[4, 4];
            for (int l = 0; l < 4; l++)
                for (int m = 0; m < 4; m++)
                    e[l, m] = stringSign * (s[0] * ZFirst[l] * ZZ[m] + s[1] * ZZ[l] * ZSecond[m]
                                            + s[2] * ZZ[l] * ZFirst[m] + s[3] * ZSecond[l] * ZZ[m]);
            bonds = new[] { new CoupledSpinCells.DiagonalBond(0, 1, e) };
        }
        return new CoupledSpinCells(Spin32, gens, siteTerms: terms, diagonalBonds: bonds);
    }

    private static Dictionary<Cell, Dictionary<Cell, GaussianRational>> RowsOf(CoupledSpinCells cs)
    {
        int d = cs.StateCount;
        var rows = new Dictionary<Cell, Dictionary<Cell, GaussianRational>>();
        for (int u = 0; u < d; u++)
            for (int v = 0; v < d; v++)
            {
                var col = new Cell(u, v);
                foreach (var (row, val) in cs.Apply(col))
                {
                    if (!rows.TryGetValue(row, out var r)) rows[row] = r = new Dictionary<Cell, GaussianRational>();
                    r[col] = val;
                }
            }
        return rows;
    }

    /// <summary>The transpose after S_XY, M(ρ) = (X^⊗2n·ρ·Y^⊗2n)ᵀ, carries |u⟩⟨v| to Sign(v)·|v̄⟩⟨ū| and |x⟩⟨y| back by
    /// M⁻¹|x⟩⟨y| = Sign(x̄)·|ȳ⟩⟨x̄|; read against −L(−J₀; H)† − c for H the real diagonal members of F·Hᵀ·F = −H, the
    /// Z strings of odd length, the rates and H kept.</summary>
    private static TransposedFlipReading ReadTransposedFlip(int n, DeterministicRationals draw)
    {
        var rates = Enumerable.Range(0, n).Select(_ => Directed(draw.Next(1, 15), draw.Next(1, 15), draw.Next(15, 29),
            draw.Next(1, 15), draw.Next(15, 29))).ToArray();
        var a = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 7)).ToArray();
        var b = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 9)).ToArray();
        var s = new[] { draw.NonZero(20, 5), draw.NonZero(20, 3), draw.NonZero(20, 7), draw.NonZero(20, 9) };
        var q = Enumerable.Range(0, n).Select(_ => draw.NonZero(20, 7)).ToArray();
        var none = Enumerable.Repeat(BigRational.Zero, n).ToArray();
        var minusJ0 = rates.Select(r => Directed(-r.J0, r.ByOrder(1), r.ByOrder(-1), r.ByOrder(2), r.ByOrder(-2))).ToArray();

        var full = ZStringCells(n, rates, none, a, b, s, 1, 1);
        var target = RowsOf(ZStringCells(n, minusJ0, none, a, b, s, 1, 1));
        var even = ZStringCells(n, rates, q, a, b, s, 1, 1);
        var evenTarget = RowsOf(ZStringCells(n, minusJ0, q, a, b, s, 1, 1));
        var sxyTarget = RowsOf(ZStringCells(n, minusJ0, none, a, b, s, -1, -1));   // F·H·F = −H for odd Z strings
        var threeTarget = n == 2 ? RowsOf(ZStringCells(n, minusJ0, none, a, b, s, 1, -1)) : null;

        int d = full.StateCount;
        int Pop(int state) { int p = 0; for (int k = 0; k < n; k++) { int l = full.LevelOf(state, k); p += (l >> 1) + (l & 1); } return p; }
        var phase = (2 * n) % 4 == 0 ? GaussianRational.One : -GaussianRational.One;   // (−i)^(2n)
        GaussianRational Sign(int state) => Pop(state) % 2 == 0 ? phase : -phase;
        int Flip(int state) => d - 1 - state;
        var c = Enumerable.Range(0, n).Aggregate(BigRational.Zero, (t, k) => t + Ladders.Aggregate(BigRational.Zero, (u, m) => u + 3 * rates[k].ByOrder(m)));

        Dictionary<Cell, GaussianRational> Mlm(CoupledSpinCells cs, Cell cell)
        {
            // M⁻¹|x⟩⟨y| = Sign(x̄)·|ȳ⟩⟨x̄|, then L, then M|p⟩⟨r| = Sign(r)·|r̄⟩⟨p̄|
            var x = new Dictionary<Cell, GaussianRational>();
            var pre = Sign(Flip(cell.Ket));
            foreach (var (img, val) in cs.Apply(new Cell(Flip(cell.Bra), Flip(cell.Ket))))
                Add(x, new Cell(Flip(img.Bra), Flip(img.Ket)), val * pre * Sign(img.Bra));
            return x;
        }
        int Off(Dictionary<Cell, GaussianRational> mlm, Dictionary<Cell, Dictionary<Cell, GaussianRational>> rows, Cell cell)
        {
            if (rows.TryGetValue(cell, out var tr)) foreach (var (col, val) in tr) Add(mlm, col, val.Conjugate);
            Add(mlm, cell, c);
            return NonZero(mlm);
        }

        int off = 0, evenOff = 0, sxyOff = 0, threeOff = 0;
        for (int u = 0; u < d; u++)
            for (int v = 0; v < d; v++)
            {
                var cell = new Cell(u, v);
                off += Off(Mlm(full, cell), target, cell);
                evenOff += Off(Mlm(even, cell), evenTarget, cell);
                sxyOff += Off(Mlm(full, cell), sxyTarget, cell);
                if (threeTarget is not null) threeOff += Off(Mlm(full, cell), threeTarget, cell);
            }
        return new TransposedFlipReading(n, d * d, off, evenOff, sxyOff, threeTarget is null ? null : threeOff, c);
    }

    private static Dictionary<Cell, GaussianRational> Copy(Dictionary<Cell, GaussianRational> x) => new(x);

    private static void Add(Dictionary<Cell, GaussianRational> x, Cell c, GaussianRational v) =>
        x[c] = (x.TryGetValue(c, out var old) ? old : GaussianRational.Zero) + v;

    private static void Merge(Dictionary<Cell, GaussianRational> x, IReadOnlyDictionary<Cell, GaussianRational> y, int sign)
    {
        foreach (var (c, v) in y) Add(x, c, sign * v);
    }

    private static int NonZero(Dictionary<Cell, GaussianRational> x) => x.Values.Count(v => !v.IsZero);

    // ===== IInspectable =====

    public string DisplayName => "SodiumUnequalRatesWitness (the mirror at unequal up and down rates)";

    private static string Verdict(bool ok, string yes, string no) => ok ? yes : no;

    public string Summary =>
        $"spins 3/2 with every jump T₂ₘ at a rate of its own, offsets, splittings, the Ising coupling and Z strings of odd length, exact over ℚ(i) at one and two nuclei, the " +
        $"cells acted on one at a time (CoupledSpinCells over Core's T₂ₘ generator): S·L·S⁻¹ = −L + 2L_J₀ − {{K, ·}} " +
        $"{Verdict(PriceHolds, "on every cell, K the levels' escape rates (a number price misses)", "does NOT hold")}; read with the chain at the exchanged " +
        $"rates, S·L·S⁻¹ = −L_H − D(−J₀; r̃)† − c, {Verdict(ReversedHolds, "on every cell (the exchange alone and the adjoint alone miss)", "does NOT hold")}; " +
        $"F137's S_XY, the spin flip m ↦ −m composed with S_IZ, {Verdict(FlipHolds, "carries L onto −L(−J₀; F·H·F)† − c on every cell, the rates kept and the offsets reversed (with the offsets kept it misses)", "does NOT hold")}; " +
        $"the transpose after S_XY {Verdict(TransposedFlipHolds, "carries L onto −L(−J₀; H)† − c on every cell for H made of Z strings of odd length, the rates and H kept (with a splitting added, against S_XY's own target, and at two nuclei with the strings on three bits reversed, it misses)", "does NOT hold")}; " +
        $"the escape rates {Verdict(EscapeRatesReadOffTheGenerator && EscapeRatesDiffer, "read off the generator, four different values", "NOT as stated")}; " +
        $"the gauged one-site generator {Verdict(GaugedIsPhysical, "is the physical one", "is NOT the physical one")}.";

    public IEnumerable<IInspectable> Children
    {
        get
        {
            yield return new InspectableNode(
                displayName: "the price as an operator",
                summary: "S·L·S⁻¹ + L − 2L_J₀ + {K, ·} on every cell, K(u) + K(v) on |u⟩⟨v|, K the escape rates 3(r₋₁ + r₋₂), 3(r₊₁ + r₋₂), 3(r₋₁ + r₊₂), " +
                         "3(r₊₁ + r₊₂) of the levels 3/2, 1/2, −1/2, −3/2 summed over the nuclei: " +
                         string.Join("; ", Readings.Select(x => $"n = {x.N}: {x.Cells} cells, entries off {x.PriceEntriesOff} (with the number 2·mean K: {x.NumberPriceEntriesOff})")) +
                         $" ({Verdict(PriceHolds, "exact", "NOT exact")}). One nucleus at (J₀; r₊₁, r₋₁, r₊₂, r₋₂) = (5; 7, 2, 11, 4): the diagonal of −L on the populations " +
                         $"{Verdict(EscapeRatesReadOffTheGenerator, "is the escape rates", "is NOT the escape rates")}, " +
                         $"{Verdict(EscapeRatesDiffer, "four different values", "NOT four values")}; the gauged generator {Verdict(GaugedIsPhysical, "the physical one", "NOT the physical one")}.",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "S against the chain at the exchanged rates",
                summary: "S·L·S⁻¹ + L_H + D(−J₀; r̃)† + c on every cell, r̃ every pair's two rates exchanged, D† the dissipator's adjoint: " +
                         string.Join("; ", Readings.Select(x => $"n = {x.N}: c = {x.C}, entries off {x.ReversedEntriesOff} (the exchange alone {x.ExchangeAloneEntriesOff}, the adjoint alone {x.AdjointAloneEntriesOff})")) +
                         $" ({Verdict(ReversedHolds, "exact", "NOT exact")}).",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the spin flip brings the rates back",
                summary: "S_XY·L·S_XY⁻¹ + L(−J₀; F·H·F)† + c on every cell, S_XY(ρ) = X^⊗2n·ρ·Y^⊗2n, F137's spin flip composed with S_IZ: the flip m ↦ −m " +
                         "exchanges each pair's raising and lowering jump back and reverses every term of H odd under the flip, here the offsets, so the chain meets the reflection of itself at its own rates with J₀ and the offsets reversed: " +
                         string.Join("; ", Flips.Select(x => $"n = {x.N}: entries off {x.EntriesOff} (with the offsets kept {x.OffsetsKeptEntriesOff})")) +
                         $" ({Verdict(FlipHolds, "exact", "NOT exact")}); for an H even under the flip, commuting with every ZZ_k and keeping the order, every piece of one coherence order and one bright set pairs about −s_B (the verifier's).",
                provenance: NodeProvenance.Live);

            yield return new InspectableNode(
                displayName: "the transpose after S_XY",
                summary: "M·L·M⁻¹ + L(−J₀; H)† + c on every cell, M(ρ) = (X^⊗2n·ρ·Y^⊗2n)ᵀ = (−1)^n·F(S(ρ)), the spin flip after S, " +
                         "for an H that commutes with Q and every ZZ_k and is odd " +
                         "under the flip and the transpose together, F·Hᵀ·F = −H; read with every Z string of odd length, a lone Z on each bit with a " +
                         "coefficient of its own and at two nuclei the four strings on three bits, so the chain meets the reflection of itself at its own rates with J₀ reversed and H kept: " +
                         string.Join("; ", TransposedFlips.Select(x => $"n = {x.N}: entries off {x.EntriesOff} (a splitting added on every nucleus, against that model's own form, {x.EvenTermEntriesOff}; S_XY's target, H reversed, {x.SxyTargetEntriesOff}" +
                             (x.ThreeBitReversedEntriesOff is int t ? $"; the strings on three bits alone reversed, {t}" : "") + ")")) +
                         $" ({Verdict(TransposedFlipHolds, "exact", "NOT exact")}); the parts pairing about −s_B and, for the real diagonal member, every piece in the parent page's form are the verifier's, " +
                         "as are two members that are not diagonal, one real (XX⊗ZI) and one not (YX⊗ZI).",
                provenance: NodeProvenance.Live);

            yield return Turns;
            yield return SharpSubspaces;
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
