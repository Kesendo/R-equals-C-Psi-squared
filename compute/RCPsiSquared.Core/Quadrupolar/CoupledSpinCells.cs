using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Core.Quadrupolar;

/// <summary>Coupled spins on a graph, the generator applied to one cell |u⟩⟨v| at a time, exactly. n sites of
/// one spin I (<see cref="SpinSpace"/>), each with its own one-site generator (a d² × d² matrix on the row-major
/// vec, as <see cref="QuadrupolarGenerator.Gauged"/> gives it), and a Hamiltonian of diagonal one-site terms,
/// diagonal two-site terms (a·I_z ⊗ I_z among them) and flip-flops b·(I₊ ⊗ I₋ + I₋ ⊗ I₊) on pairs of sites.
/// Everything is held in the product gauge of <see cref="SpinSpace"/>: the one-site generators as given there,
/// the ladders gauged (I₊ ones on the superdiagonal, I₋ carrying a(m)²), so every entry is rational at every I;
/// the gauge scales the cell |u⟩⟨v| by σ_u/σ_v (<see cref="GaugeFactorSquared"/>), and on a set of cells that
/// share one factor the restricted generator is the physical one. At spin 3/2 and 1/2 the gauged one-site
/// quadrupolar generator is the physical one (<c>QuadrupolarGeneratorTests</c>).
///
/// <para>A state is the base-d number of its levels, site 0 the most significant digit (the first Kronecker factor,
/// as in <see cref="GeneratorComposition.KroneckerSum"/>), level 0 being m = I; the cell |u⟩⟨v| is the vec index
/// d^n·u + v. The left action −i·H|u⟩⟨v| reads the column u of H, the right action i·|u⟩⟨v|H the row v (in the
/// gauge H is not symmetric). A flip-flop may keep only some transitions l − 1 ↔ l (l = 1 … d − 1; the central
/// transition of a spin 3/2 is l = 2), and with splittings q_k given it is secular: an element is kept only where
/// it conserves Σ_k q_k·m_k², the energy of the splittings (q/3)(3I_z² − I(I + 1)).</para>
///
/// <para>Built for the sodium chain's top coherence orders (<c>experiments/nmr/THE_SODIUM_CHAIN_TOP_ORDERS.md</c>), where a
/// block of a few cells is read out of a generator of dimension 16^n; tested against the dense two-site generator
/// composed from <see cref="GeneratorComposition.KroneckerSum"/> and <see cref="QuadrupolarGenerator.CommutatorPart"/>
/// on every cell (<c>CoupledSpinCellsTests</c>).</para></summary>
public sealed class CoupledSpinCells
{
    /// <summary>A diagonal one-site term: H gains Energy[l] on the states whose site is at level l.</summary>
    public sealed record SiteTerm(int Site, IReadOnlyList<BigRational> Energy);

    /// <summary>A diagonal two-site term: H gains Energy[l, l′] on the states whose first site is at level l and
    /// whose second is at level l′.</summary>
    public sealed record DiagonalBond(int First, int Second, BigRational[,] Energy)
    {
        /// <summary>a·I_z ⊗ I_z on the two sites.</summary>
        public static DiagonalBond Ising(SpinSpace space, int first, int second, BigRational a)
        {
            ArgumentNullException.ThrowIfNull(space);
            int d = space.Levels;
            var e = new BigRational[d, d];
            for (int l = 0; l < d; l++)
                for (int k = 0; k < d; k++) e[l, k] = a * space.M(l) * space.M(k);
            return new DiagonalBond(first, second, e);
        }
    }

    /// <summary>B·(I₊ ⊗ I₋ + I₋ ⊗ I₊) on two sites; with Transitions given, the ladders keep only the transitions
    /// l − 1 ↔ l listed.</summary>
    public sealed record FlipFlop(int First, int Second, BigRational B, IReadOnlyList<int>? Transitions = null);

    /// <summary>The cell |Ket⟩⟨Bra|.</summary>
    public readonly record struct Cell(int Ket, int Bra);

    /// <summary>The largest d^n held: a cell is two states, each an int.</summary>
    public const int MaxStateCount = 1 << 24;

    private readonly (int Row, GaussianRational Value)[][][] _columns;   // [site][local cell] → its column
    private readonly IReadOnlyList<SiteTerm> _siteTerms;
    private readonly IReadOnlyList<DiagonalBond> _diagonalBonds;
    private readonly IReadOnlyList<FlipFlop> _flipFlops;
    private readonly bool[][] _transitionKept;                            // [flip-flop][l]
    private readonly IReadOnlyList<BigRational>? _splittings;
    private readonly int[] _power;                                        // d^(n − 1 − k), the place value of site k

    public CoupledSpinCells(SpinSpace space, IReadOnlyList<GaussianRational[,]> siteGenerators,
        IReadOnlyList<SiteTerm>? siteTerms = null, IReadOnlyList<DiagonalBond>? diagonalBonds = null,
        IReadOnlyList<FlipFlop>? flipFlops = null, IReadOnlyList<BigRational>? secularSplittings = null)
    {
        Space = space ?? throw new ArgumentNullException(nameof(space));
        ArgumentNullException.ThrowIfNull(siteGenerators);
        if (siteGenerators.Count == 0) throw new ArgumentException("at least one site.", nameof(siteGenerators));
        Sites = siteGenerators.Count;
        Levels = space.Levels;
        long states = 1;
        for (int k = 0; k < Sites; k++)
        {
            states *= Levels;
            if (states > MaxStateCount) throw new ArgumentException($"d^n above {MaxStateCount}.", nameof(siteGenerators));
        }
        StateCount = (int)states;
        _power = new int[Sites];
        for (int k = Sites - 1, p = 1; k >= 0; k--, p *= Levels) _power[k] = p;

        int dd = Levels * Levels;
        _columns = new (int, GaussianRational)[Sites][][];
        for (int k = 0; k < Sites; k++)
        {
            var g = siteGenerators[k] ?? throw new ArgumentException("a site generator is null.", nameof(siteGenerators));
            if (g.GetLength(0) != dd || g.GetLength(1) != dd)
                throw new ArgumentException($"site {k}: a generator of {dd} × {dd} for d = {Levels}.", nameof(siteGenerators));
            _columns[k] = new (int, GaussianRational)[dd][];
            for (int c = 0; c < dd; c++)
            {
                var col = new List<(int, GaussianRational)>();
                for (int r = 0; r < dd; r++) if (!g[r, c].IsZero) col.Add((r, g[r, c]));
                _columns[k][c] = col.ToArray();
            }
        }

        _siteTerms = siteTerms ?? Array.Empty<SiteTerm>();
        foreach (var t in _siteTerms)
        {
            CheckSite(t.Site, nameof(siteTerms));
            if (t.Energy is null || t.Energy.Count != Levels) throw new ArgumentException($"a site term needs {Levels} energies.", nameof(siteTerms));
        }
        _diagonalBonds = diagonalBonds ?? Array.Empty<DiagonalBond>();
        foreach (var b in _diagonalBonds)
        {
            CheckPair(b.First, b.Second, nameof(diagonalBonds));
            if (b.Energy is null || b.Energy.GetLength(0) != Levels || b.Energy.GetLength(1) != Levels)
                throw new ArgumentException($"a diagonal bond needs a {Levels} × {Levels} table.", nameof(diagonalBonds));
        }
        _flipFlops = flipFlops ?? Array.Empty<FlipFlop>();
        _transitionKept = new bool[_flipFlops.Count][];
        for (int f = 0; f < _flipFlops.Count; f++)
        {
            var ff = _flipFlops[f];
            CheckPair(ff.First, ff.Second, nameof(flipFlops));
            var kept = new bool[Levels];
            if (ff.Transitions is null) for (int l = 1; l < Levels; l++) kept[l] = true;
            else
                foreach (int l in ff.Transitions)
                {
                    if (l < 1 || l >= Levels) throw new ArgumentException($"a transition l − 1 ↔ l needs 1 ≤ l ≤ {Levels - 1}.", nameof(flipFlops));
                    kept[l] = true;
                }
            _transitionKept[f] = kept;
        }
        if (secularSplittings is not null && secularSplittings.Count != Sites)
            throw new ArgumentException($"one splitting per site ({Sites}).", nameof(secularSplittings));
        _splittings = secularSplittings;
    }

    public SpinSpace Space { get; }
    public int Sites { get; }
    public int Levels { get; }

    /// <summary>d^n, the number of states.</summary>
    public int StateCount { get; }

    /// <summary>The level of <paramref name="site"/> in <paramref name="state"/>.</summary>
    public int LevelOf(int state, int site) => state / _power[site] % Levels;

    /// <summary>The state with the given levels, site 0 first.</summary>
    public int StateOf(IReadOnlyList<int> levels)
    {
        ArgumentNullException.ThrowIfNull(levels);
        if (levels.Count != Sites) throw new ArgumentException($"{Sites} levels.", nameof(levels));
        int s = 0;
        for (int k = 0; k < Sites; k++)
        {
            if (levels[k] < 0 || levels[k] >= Levels) throw new ArgumentOutOfRangeException(nameof(levels));
            s += levels[k] * _power[k];
        }
        return s;
    }

    /// <summary>The coherence order Σ_k (m_k − m′_k) of |m⟩⟨m′|, which is Σ_k (l′_k − l_k) in levels.</summary>
    public int Order(Cell c)
    {
        int p = 0;
        for (int k = 0; k < Sites; k++) p += LevelOf(c.Bra, k) - LevelOf(c.Ket, k);
        return p;
    }

    /// <summary>(σ_u/σ_v)², the square of the factor by which the gauge scales the cell |u⟩⟨v|.</summary>
    public BigRational GaugeFactorSquared(Cell c)
    {
        var f = BigRational.One;
        for (int k = 0; k < Sites; k++)
            f = f * Space.GaugeWeightSquared(LevelOf(c.Ket, k)) / Space.GaugeWeightSquared(LevelOf(c.Bra, k));
        return f;
    }

    /// <summary>Every cell of the given order (an enumeration over all d^(2n) cells).</summary>
    public IEnumerable<Cell> CellsOfOrder(int order)
    {
        for (int ket = 0; ket < StateCount; ket++)
            for (int bra = 0; bra < StateCount; bra++)
            {
                var c = new Cell(ket, bra);
                if (Order(c) == order) yield return c;
            }
    }

    /// <summary>L(|u⟩⟨v|) as cells and their coefficients, no zero stored.</summary>
    public IReadOnlyDictionary<Cell, GaussianRational> Apply(Cell c)
    {
        var acc = new Dictionary<Cell, GaussianRational>();
        void Put(int ket, int bra, GaussianRational v)
        {
            if (v.IsZero) return;
            var key = new Cell(ket, bra);
            acc[key] = acc.TryGetValue(key, out var old) ? old + v : v;
        }

        for (int k = 0; k < Sites; k++)
        {
            int lu = LevelOf(c.Ket, k), lv = LevelOf(c.Bra, k);
            foreach (var (row, value) in _columns[k][Levels * lu + lv])
                Put(c.Ket + (row / Levels - lu) * _power[k], c.Bra + (row % Levels - lv) * _power[k], value);
        }

        Put(c.Ket, c.Bra, -GaussianRational.I * (DiagonalEnergy(c.Ket) - DiagonalEnergy(c.Bra)));

        foreach (var (ket, bra, value, _) in FlipFlopElements(c))
            Put(ket, bra, value);

        foreach (var key in acc.Where(kv => kv.Value.IsZero).Select(kv => kv.Key).ToList()) acc.Remove(key);
        return acc;
    }

    /// <summary>The generator restricted to <paramref name="cells"/>: Block[r, c] is the coefficient of cells[r] in
    /// L(cells[c]); <paramref name="leak"/> counts the nonzero coefficients on cells outside the set.</summary>
    public GaussianRational[,] Restrict(IReadOnlyList<Cell> cells, out int leak)
    {
        ArgumentNullException.ThrowIfNull(cells);
        var index = new Dictionary<Cell, int>();
        for (int i = 0; i < cells.Count; i++)
            if (!index.TryAdd(cells[i], i)) throw new ArgumentException("a cell appears twice.", nameof(cells));
        var block = GaussianRationalMatrix.Zero(cells.Count);
        leak = 0;
        for (int col = 0; col < cells.Count; col++)
            foreach (var (cell, value) in Apply(cells[col]))
            {
                if (index.TryGetValue(cell, out int row)) block[row, col] = value;
                else leak++;
            }
        return block;
    }

    /// <summary>For each flip-flop element this generator applies to the cell, on either side, a(m)²·a(m′)², the
    /// product of the two ladder squares, whose root times |b| is the element's physical amplitude: at spin 3/2
    /// 9 for two satellite steps, 16 for two central ones, 12 for one of each (√3·2, the √3 step).</summary>
    public IReadOnlyList<BigRational> FlipFlopLadderSquares(Cell c) =>
        FlipFlopElements(c).Select(e => e.LadderSquares).ToArray();

    private IEnumerable<(int Ket, int Bra, GaussianRational Value, BigRational LadderSquares)> FlipFlopElements(Cell c)
    {
        for (int f = 0; f < _flipFlops.Count; f++)
        {
            var ff = _flipFlops[f];
            var kept = _transitionKept[f];
            foreach (var (x, y) in new[] { (ff.First, ff.Second), (ff.Second, ff.First) })
            {
                // B·I₊ on x, I₋ on y. Left: −i·T|u⟩, level x down by one (transition lx), level y up (transition ly + 1).
                int lx = LevelOf(c.Ket, x), ly = LevelOf(c.Ket, y);
                if (lx >= 1 && ly <= Levels - 2 && kept[lx] && kept[ly + 1]
                    && Secular(x, lx, lx - 1, y, ly, ly + 1))
                {
                    var amplitude = ff.B * Space.RaiseSquared(ly + 1);
                    yield return (c.Ket + (-1) * _power[x] + _power[y], c.Bra, -GaussianRational.I * amplitude,
                                  Space.RaiseSquared(lx) * Space.RaiseSquared(ly + 1));
                }
                // Right: i·|u⟩⟨v|T, the row v: ⟨v|T = Σ_w T[v, w]⟨w|, level x up by one in w, level y down.
                int bx = LevelOf(c.Bra, x), by = LevelOf(c.Bra, y);
                if (bx <= Levels - 2 && by >= 1 && kept[bx + 1] && kept[by]
                    && Secular(x, bx, bx + 1, y, by, by - 1))
                {
                    var amplitude = ff.B * Space.RaiseSquared(by);
                    yield return (c.Ket, c.Bra + _power[x] - _power[y], GaussianRational.I * amplitude,
                                  Space.RaiseSquared(bx + 1) * Space.RaiseSquared(by));
                }
            }
        }
    }

    /// <summary>Whether moving site x from level a to a′ and site y from b to b′ keeps Σ_k q_k·m_k² (always, when
    /// the coupling is not secular).</summary>
    private bool Secular(int x, int a, int aNew, int y, int b, int bNew)
    {
        if (_splittings is null) return true;
        BigRational Sq(int l) => Space.M(l) * Space.M(l);
        return (_splittings[x] * (Sq(aNew) - Sq(a)) + _splittings[y] * (Sq(bNew) - Sq(b))).IsZero;
    }

    private BigRational DiagonalEnergy(int state)
    {
        var e = BigRational.Zero;
        foreach (var t in _siteTerms) e += t.Energy[LevelOf(state, t.Site)];
        foreach (var b in _diagonalBonds) e += b.Energy[LevelOf(state, b.First), LevelOf(state, b.Second)];
        return e;
    }

    private void CheckSite(int site, string param)
    {
        if (site < 0 || site >= Sites) throw new ArgumentException($"site {site} outside 0 … {Sites - 1}.", param);
    }

    private void CheckPair(int a, int b, string param)
    {
        CheckSite(a, param);
        CheckSite(b, param);
        if (a == b) throw new ArgumentException("a two-site term needs two sites.", param);
    }
}
