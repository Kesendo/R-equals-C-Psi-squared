using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The live witness of <c>docs/proofs/PROOF_ONE_RATIO_STEADY_CURRENT.md</c>: a hopping chain
/// H = J·Σ(X_nX_{n+1} + Y_nY_{n+1}) + Σ h_n Z_n under Z-dephasing γ_n(Z_nρZ_n − ρ) with a drive that keeps a
/// steady current. If the energy step of every bond, D_n = 2(h_{n+1} − h_n), stands in one ratio τ to its pair
/// width, W_n = 2(γ_n + γ_{n+1}) plus the drive's share, the one-body matrix ρ_ab = ⟨c_b†c_a⟩ of the steady
/// state holds no entry beyond nearest neighbours, every neighbour entry is (τ + i)·η/(4J), and the current η
/// is the hopping value. With the return jump the chain holds one excitation and that matrix is its state;
/// between two baths it is the matrix of two-point correlations, and the state of many excitations holds other
/// correlations across distance, which this witness does not read.
///
/// <para>What is recomputed at inspect time, all of it in exact arithmetic over ℚ(i) and compared with ==:
/// (1) the bridge, at N = 3: the Lindbladian on the full 8-dimensional space, built here from Pauli matrices,
/// acts on the one-body matrix ρ_ab = ⟨c_b†c_a⟩ as the N × N equations say, entry by entry, and does not when
/// the pair width is written γ_a + γ_b; (2) the steady state of the N × N equations for the chain of this
/// witness, by elimination, with no use of the closed form; (3) the closed form of the page read against it:
/// the current against the hopping value, the far entries against zero, the neighbour entries and the
/// occupation steps against their formulas; (4) a control, the same chain with one more width added to the step
/// of its first bond, so that this bond has the ratio τ + 1. By part (a) of the page its far entries cannot all
/// vanish. Between two baths part (d) puts its current strictly above its hopping value. With the return jump the
/// current has no converse: it is read, and it can equal the hopping value (N = 3, τ = 0 at the default rates
/// gives 8/31 for both).</para>
///
/// <para>The two drives: <see cref="DriveKind.ReturnJump"/>, the jump a_1†a_N at rate g in the space of one
/// excitation, and <see cref="DriveKind.TwoBaths"/>, the jump a_1† on the first site and a_N on the last, both
/// at rate G. The excitation is the state with Z = −1, a = |0⟩⟨1|.</para>
///
/// <para>Anchors: <c>docs/proofs/PROOF_ONE_RATIO_STEADY_CURRENT.md</c> and its gate
/// <c>simulations/one_ratio_steady_current.py</c>. Of the gate's rows this witness repeats in C#: the bridge of
/// row A at N = 3 with one wrong convention, row C for its own chain, one mutation of row E, and the first chain
/// of row X as its default. Part (d) is read only on the control.</para></summary>
public sealed class OneRatioSteadyCurrentWitness : IInspectable
{
    public enum DriveKind { ReturnJump, TwoBaths }

    /// <summary>What one exact solve gives.</summary>
    public sealed record Reading(
        BigRational Current,
        BigRational HoppingValue,
        IReadOnlyList<GaussianRational> NeighbourEntries,
        IReadOnlyList<BigRational> Occupations,
        int FarEntriesNotZero,
        int FarEntries);

    public int N { get; }
    public DriveKind Drive { get; }
    public BigRational J { get; }
    public BigRational Tau { get; }
    public BigRational Rate { get; }
    public IReadOnlyList<BigRational> Gamma { get; }
    public IReadOnlyList<BigRational> Widths { get; }
    public IReadOnlyList<BigRational> Fields { get; }

    private readonly Lazy<Reading> _oneRatio;
    private readonly Lazy<Reading> _control;
    private readonly Lazy<(bool Holds, bool WrongWidthFails)> _bridge;

    /// <summary>The chain whose steps are τ times its widths. Defaults: the example of the page, N = 4,
    /// J = 1, rates (¼, ½, ¼, ½), drive rate 1, τ = 1, the return jump.</summary>
    public OneRatioSteadyCurrentWitness(
        int n = 4,
        DriveKind drive = DriveKind.ReturnJump,
        BigRational? tau = null,
        BigRational? j = null,
        IReadOnlyList<BigRational>? gamma = null,
        BigRational? rate = null)
    {
        if (n < 3 || n > 8)
            throw new ArgumentOutOfRangeException(nameof(n), $"N must be between 3 and 8 (an N² × N² exact solve); got {n}");
        N = n;
        Drive = drive;
        Tau = tau ?? BigRational.One;
        J = j ?? BigRational.One;
        Rate = rate ?? BigRational.One;
        if (J.IsZero) throw new ArgumentOutOfRangeException(nameof(j), "the coupling J must not be zero");
        if (Rate.Sign <= 0) throw new ArgumentOutOfRangeException(nameof(rate), "the drive's rate must be positive");
        Gamma = gamma ?? DefaultRates(n);
        if (Gamma.Count != n) throw new ArgumentException($"need {n} rates; got {Gamma.Count}", nameof(gamma));
        if (Gamma.Any(x => x.Sign < 0)) throw new ArgumentOutOfRangeException(nameof(gamma), "rates must not be negative");

        Widths = PairWidths(Gamma, drive, Rate);
        if (Widths.Any(w => w.IsZero))
            throw new ArgumentException("every bond needs a width here (a rate on one of its sites, or the drive): " +
                                        "the control changes the ratio of the first bond against the others", nameof(gamma));
        var steps = Widths.Select(w => Tau * w).ToArray();
        Fields = FieldsFromSteps(steps);

        var couplings = Enumerable.Repeat(J, n - 1).ToArray();
        _oneRatio = new Lazy<Reading>(() => Read(couplings, Fields, Gamma, drive, Rate));
        _control = new Lazy<Reading>(() =>
        {
            var spoiled = (BigRational[])steps.Clone();
            spoiled[0] += Widths[0];                                         // the ratio τ + 1 on the first bond
            return Read(couplings, FieldsFromSteps(spoiled), Gamma, drive, Rate);
        });
        _bridge = new Lazy<(bool Holds, bool WrongWidthFails)>(() =>
        {
            // N = 3 with unequal couplings, fields and rates, so that no convention passes by a symmetry.
            var jb = new[] { new BigRational(7, 13), new BigRational(5, 11) };
            var h = new[] { new BigRational(2, 7), new BigRational(-3, 11), new BigRational(9, 13) };
            var g = new[] { new BigRational(3, 11), new BigRational(2, 7), new BigRational(5, 13) };
            var r = new BigRational(4, 17);
            return (BridgeMatches(jb, h, g, drive, r, widthFactor: 2),
                    !BridgeMatches(jb, h, g, drive, r, widthFactor: 1));
        });
    }

    /// <summary>¼ on the odd sites and ½ on the even ones, counted from 1: the rates of the page's example.</summary>
    public static BigRational[] DefaultRates(int n) =>
        Enumerable.Range(1, n).Select(l => l % 2 == 1 ? new BigRational(1, 4) : new BigRational(1, 2)).ToArray();

    /// <summary>"5/3", "-7/4" or "2" as an exact number.</summary>
    public static BigRational ParseRational(string text)
    {
        var parts = text.Trim().Split('/');
        if (parts.Length is < 1 or > 2) throw new FormatException($"not a fraction: '{text}'");
        var num = BigInteger.Parse(parts[0].Trim(), System.Globalization.CultureInfo.InvariantCulture);
        var den = parts.Length == 2
            ? BigInteger.Parse(parts[1].Trim(), System.Globalization.CultureInfo.InvariantCulture)
            : BigInteger.One;
        return new BigRational(num, den);
    }

    public Reading OneRatio => _oneRatio.Value;
    public Reading Control => _control.Value;
    public bool BridgeHolds => _bridge.Value.Holds;
    public bool BridgeFailsWithWrongWidth => _bridge.Value.WrongWidthFails;

    public bool CurrentIsHoppingValue => OneRatio.Current == OneRatio.HoppingValue;
    public bool NoFarEntry => OneRatio.FarEntriesNotZero == 0;

    /// <summary>Every neighbour entry equals (τ + i)·η/(4J), sign included.</summary>
    public bool NeighbourEntriesAreClosedForm
    {
        get
        {
            var eta = OneRatio.Current;
            var want = new GaussianRational(Tau * eta / (4 * J), eta / (4 * J));
            return OneRatio.NeighbourEntries.All(c => c == want);
        }
    }

    /// <summary>p_n − p_{n+1} = η·(1 + τ²)·W_n/(8J²) on every bond.</summary>
    public bool OccupationStepsAreClosedForm
    {
        get
        {
            var eta = OneRatio.Current;
            for (int b = 0; b < N - 1; b++)
                if (OneRatio.Occupations[b] - OneRatio.Occupations[b + 1]
                    != eta * (1 + Tau * Tau) * Widths[b] / (8 * J * J)) return false;
            return true;
        }
    }

    /// <summary>The control chain has two ratios, so by part (a) it must hold a far entry; between two baths
    /// part (d) also puts its current strictly above its hopping value. With the return jump the current is not
    /// part of the requirement.</summary>
    public bool ControlBreaks =>
        Control.FarEntriesNotZero > 0
        && (Drive == DriveKind.ReturnJump || (Control.Current - Control.HoppingValue).Sign > 0);

    /// <summary>A reading: does the control's current differ from its hopping value?</summary>
    public bool ControlCurrentDiffers => Control.Current != Control.HoppingValue;

    public bool AllHold => BridgeHolds && BridgeFailsWithWrongWidth && CurrentIsHoppingValue && NoFarEntry
                           && NeighbourEntriesAreClosedForm && OccupationStepsAreClosedForm && ControlBreaks;

    // ------------------------------------------------------------------------------------------------------
    // The N × N equations
    // ------------------------------------------------------------------------------------------------------

    /// <summary>W_n = 2(γ_n + γ_{n+1}) plus the drive's share: half the rate on the last bond for the return
    /// jump, on the first and on the last bond between two baths.</summary>
    public static BigRational[] PairWidths(IReadOnlyList<BigRational> gamma, DriveKind drive, BigRational rate)
    {
        int n = gamma.Count;
        var w = new BigRational[n - 1];
        for (int b = 0; b < n - 1; b++) w[b] = 2 * (gamma[b] + gamma[b + 1]);
        w[n - 2] += rate / 2;
        if (drive == DriveKind.TwoBaths) w[0] += rate / 2;
        return w;
    }

    /// <summary>Fields with the steps D_n = 2(h_{n+1} − h_n), h_1 = 0.</summary>
    public static BigRational[] FieldsFromSteps(IReadOnlyList<BigRational> steps)
    {
        var h = new BigRational[steps.Count + 1];
        h[0] = BigRational.Zero;
        for (int b = 0; b < steps.Count; b++) h[b + 1] = h[b] + steps[b] / 2;
        return h;
    }

    /// <summary>dρ/dt = G·vec(ρ) + source, vec index a·N + b, in the house convention: hop 2J, energy of the
    /// excitation −2h, pair width widthFactor·(γ_a + γ_b) with widthFactor = 2 (the bridge feeds 1 as its
    /// control).</summary>
    public static GaussianRational[,] ReducedGenerator(
        IReadOnlyList<BigRational> couplings, IReadOnlyList<BigRational> fields, IReadOnlyList<BigRational> gamma,
        DriveKind drive, BigRational rate, out GaussianRational[] source, int widthFactor = 2)
    {
        int n = fields.Count;
        int Idx(int a, int b) => a * n + b;
        var g = GaussianRationalMatrix.Zero(n * n);
        source = Enumerable.Repeat(GaussianRational.Zero, n * n).ToArray();
        var hm = new BigRational[n, n];
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++) hm[a, b] = BigRational.Zero;
        for (int a = 0; a < n; a++) hm[a, a] = -2 * fields[a];
        for (int b = 0; b < n - 1; b++) { hm[b, b + 1] = 2 * couplings[b]; hm[b + 1, b] = 2 * couplings[b]; }

        var minusI = new GaussianRational(BigRational.Zero, -BigRational.One);
        var plusI = GaussianRational.I;
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
            {
                int r = Idx(a, b);
                for (int c = 0; c < n; c++)                                  // −i (hρ − ρh)_ab
                {
                    if (!hm[a, c].IsZero) g[r, Idx(c, b)] += minusI * hm[a, c];
                    if (!hm[c, b].IsZero) g[r, Idx(a, c)] += plusI * hm[c, b];
                }
                if (a != b) g[r, r] -= widthFactor * (gamma[a] + gamma[b]);
                int touches = (a == n - 1 ? 1 : 0) + (b == n - 1 ? 1 : 0);
                if (drive == DriveKind.TwoBaths) touches += (a == 0 ? 1 : 0) + (b == 0 ? 1 : 0);
                if (touches > 0) g[r, r] -= rate * touches / 2;
                if (a == 0 && b == 0)
                {
                    if (drive == DriveKind.ReturnJump) g[r, Idx(n - 1, n - 1)] += rate;   // the return puts it on site 1
                    else source[r] = rate;                                                // injection
                }
            }
        return g;
    }

    /// <summary>The steady state of the N × N equations by elimination over ℚ(i); the closed form is not used.</summary>
    public static GaussianRational[,] SteadyState(
        IReadOnlyList<BigRational> couplings, IReadOnlyList<BigRational> fields, IReadOnlyList<BigRational> gamma,
        DriveKind drive, BigRational rate)
    {
        int n = fields.Count;
        var a = ReducedGenerator(couplings, fields, gamma, drive, rate, out var source);
        var rhs = source.Select(s => -s).ToArray();
        if (drive == DriveKind.ReturnJump)                                   // dependent equations: put the trace in
        {
            for (int c = 0; c < n * n; c++) a[0, c] = GaussianRational.Zero;
            for (int s = 0; s < n; s++) a[0, s * n + s] = GaussianRational.One;
            rhs[0] = GaussianRational.One;
        }
        var x = Solve(a, rhs);
        var rho = GaussianRationalMatrix.Zero(n);
        for (int p = 0; p < n; p++)
            for (int q = 0; q < n; q++) rho[p, q] = x[p * n + q];
        return rho;
    }

    /// <summary>Gauss-Jordan over ℚ(i). Throws when the matrix is singular.</summary>
    public static GaussianRational[] Solve(GaussianRational[,] matrix, GaussianRational[] rhs)
    {
        int n = rhs.Length;
        var m = GaussianRationalMatrix.Zero(n, n + 1);
        for (int r = 0; r < n; r++)
        {
            for (int c = 0; c < n; c++) m[r, c] = matrix[r, c];
            m[r, n] = rhs[r];
        }
        for (int col = 0; col < n; col++)
        {
            int pivot = -1;
            for (int r = col; r < n; r++) if (!m[r, col].IsZero) { pivot = r; break; }
            if (pivot < 0) throw new InvalidOperationException("singular system: the steady state is not unique");
            if (pivot != col)
                for (int c = 0; c <= n; c++) (m[col, c], m[pivot, c]) = (m[pivot, c], m[col, c]);
            var p = m[col, col];
            for (int c = col; c <= n; c++) if (!m[col, c].IsZero) m[col, c] /= p;
            for (int r = 0; r < n; r++)
            {
                if (r == col || m[r, col].IsZero) continue;
                var f = m[r, col];
                for (int c = col; c <= n; c++) if (!m[col, c].IsZero) m[r, c] -= f * m[col, c];
            }
        }
        var x = new GaussianRational[n];
        for (int r = 0; r < n; r++) x[r] = m[r, n];
        return x;
    }

    /// <summary>Bonds with the rates k_n = 8J_n²W_n/(W_n² + D_n²) in series; a bond without width and without
    /// a step has no resistance.</summary>
    public static BigRational HoppingValueOf(
        IReadOnlyList<BigRational> couplings, IReadOnlyList<BigRational> widths, IReadOnlyList<BigRational> steps,
        DriveKind drive, BigRational rate)
    {
        int n = widths.Count + 1;
        var total = drive == DriveKind.ReturnJump ? new BigRational(n) / rate : new BigRational(2) / rate;
        for (int b = 0; b < n - 1; b++)
        {
            BigRational resistance;
            if (widths[b].IsZero)
            {
                if (!steps[b].IsZero) throw new InvalidOperationException("a bond without width and with a step");
                resistance = BigRational.Zero;
            }
            else resistance = (widths[b] * widths[b] + steps[b] * steps[b]) / (8 * couplings[b] * couplings[b] * widths[b]);
            total += drive == DriveKind.ReturnJump ? (b + 1) * resistance : resistance;
        }
        return BigRational.One / total;
    }

    /// <summary>One exact solve, read: current, hopping value, neighbour entries, occupations, far entries.</summary>
    public static Reading Read(
        IReadOnlyList<BigRational> couplings, IReadOnlyList<BigRational> fields, IReadOnlyList<BigRational> gamma,
        DriveKind drive, BigRational rate)
    {
        int n = fields.Count;
        var rho = SteadyState(couplings, fields, gamma, drive, rate);
        var widths = PairWidths(gamma, drive, rate);
        var steps = new BigRational[n - 1];
        for (int b = 0; b < n - 1; b++) steps[b] = 2 * (fields[b + 1] - fields[b]);
        int far = 0, farNotZero = 0;
        for (int p = 0; p < n; p++)
            for (int q = 0; q < n; q++)
                if (Math.Abs(p - q) >= 2) { far++; if (!rho[p, q].IsZero) farNotZero++; }
        return new Reading(
            Current: rate * rho[n - 1, n - 1].Re,
            HoppingValue: HoppingValueOf(couplings, widths, steps, drive, rate),
            NeighbourEntries: Enumerable.Range(0, n - 1).Select(b => rho[b, b + 1]).ToArray(),
            Occupations: Enumerable.Range(0, n).Select(s => rho[s, s].Re).ToArray(),
            FarEntriesNotZero: farNotZero,
            FarEntries: far);
    }

    // ------------------------------------------------------------------------------------------------------
    // The bridge: the full space, built from Pauli matrices
    // ------------------------------------------------------------------------------------------------------

    private static GaussianRational[,] Two(GaussianRational a, GaussianRational b, GaussianRational c, GaussianRational d)
    {
        var m = GaussianRationalMatrix.Zero(2);
        m[0, 0] = a; m[0, 1] = b; m[1, 0] = c; m[1, 1] = d;
        return m;
    }

    private static readonly GaussianRational Zero = GaussianRational.Zero;
    private static readonly GaussianRational One = GaussianRational.One;
    private static GaussianRational[,] PauliI => Two(One, Zero, Zero, One);
    private static GaussianRational[,] PauliX => Two(Zero, One, One, Zero);
    private static GaussianRational[,] PauliY => Two(Zero, -GaussianRational.I, GaussianRational.I, Zero);
    private static GaussianRational[,] PauliZ => Two(One, Zero, Zero, -One);
    private static GaussianRational[,] Lower => Two(Zero, One, Zero, Zero);      // a = |0⟩⟨1| = (X + iY)/2
    private static GaussianRational[,] Raise => Two(Zero, Zero, One, Zero);      // a†

    private static GaussianRational[,] Kron(GaussianRational[,] a, GaussianRational[,] b)
    {
        int ra = a.GetLength(0), ca = a.GetLength(1), rb = b.GetLength(0), cb = b.GetLength(1);
        var m = GaussianRationalMatrix.Zero(ra * rb, ca * cb);
        for (int i = 0; i < ra; i++)
            for (int j = 0; j < ca; j++)
            {
                if (a[i, j].IsZero) continue;
                for (int k = 0; k < rb; k++)
                    for (int l = 0; l < cb; l++) m[i * rb + k, j * cb + l] = a[i, j] * b[k, l];
            }
        return m;
    }

    /// <summary>The operator with the given 2 × 2 factors on the named sites (0-based, site 0 leftmost) and the
    /// identity elsewhere.</summary>
    private static GaussianRational[,] SiteOp(int n, params (int Site, GaussianRational[,] Op)[] ops)
    {
        var m = GaussianRationalMatrix.Identity(1);
        for (int l = 0; l < n; l++)
        {
            var factor = PauliI;
            foreach (var (site, op) in ops) if (site == l) factor = op;
            m = Kron(m, factor);
        }
        return m;
    }

    /// <summary>True when the Lindbladian on the full 2^N-dimensional space acts on the one-body matrix as the
    /// N × N generator with the given width factor says: for the return jump in the Schrödinger picture on the
    /// block of one excitation, between two baths in the Heisenberg picture on c_b†c_a.</summary>
    public static bool BridgeMatches(
        IReadOnlyList<BigRational> couplings, IReadOnlyList<BigRational> fields, IReadOnlyList<BigRational> gamma,
        DriveKind drive, BigRational rate, int widthFactor = 2)
    {
        int n = fields.Count;
        if (n > 4) throw new ArgumentOutOfRangeException(nameof(fields), "the bridge is built for N ≤ 4");
        int dim = 1 << n;
        var h = GaussianRationalMatrix.Zero(dim);
        for (int l = 0; l < n - 1; l++)
        {
            h = GaussianRationalMatrix.Add(h, GaussianRationalMatrix.Scale(SiteOp(n, (l, PauliX), (l + 1, PauliX)), couplings[l]));
            h = GaussianRationalMatrix.Add(h, GaussianRationalMatrix.Scale(SiteOp(n, (l, PauliY), (l + 1, PauliY)), couplings[l]));
        }
        for (int l = 0; l < n; l++)
            h = GaussianRationalMatrix.Add(h, GaussianRationalMatrix.Scale(SiteOp(n, (l, PauliZ)), fields[l]));

        var jumps = new List<(BigRational Rate, GaussianRational[,] Op)>();
        for (int l = 0; l < n; l++) if (!gamma[l].IsZero) jumps.Add((gamma[l], SiteOp(n, (l, PauliZ))));
        if (drive == DriveKind.ReturnJump) jumps.Add((rate, SiteOp(n, (0, Raise), (n - 1, Lower))));
        else { jumps.Add((rate, SiteOp(n, (0, Raise)))); jumps.Add((rate, SiteOp(n, (n - 1, Lower)))); }

        var g = ReducedGenerator(couplings, fields, gamma, drive, rate, out var source, widthFactor);
        int Idx(int a, int b) => a * n + b;
        var half = new BigRational(1, 2);

        GaussianRational[,] Apply(GaussianRational[,] x, bool adjoint)
        {
            // Schrödinger: −i[H, x] + Σ r (L x L† − ½{L†L, x});  Heisenberg: +i[H, x] + Σ r (L† x L − ½{L†L, x})
            var comm = GaussianRationalMatrix.Subtract(GaussianRationalMatrix.Multiply(h, x), GaussianRationalMatrix.Multiply(x, h));
            var result = GaussianRationalMatrix.Scale(comm, adjoint ? GaussianRational.I : -GaussianRational.I);
            foreach (var (r, op) in jumps)
            {
                var opDag = GaussianRationalMatrix.Adjoint(op);
                var dagOp = GaussianRationalMatrix.Multiply(opDag, op);
                var sandwich = adjoint
                    ? GaussianRationalMatrix.Multiply(GaussianRationalMatrix.Multiply(opDag, x), op)
                    : GaussianRationalMatrix.Multiply(GaussianRationalMatrix.Multiply(op, x), opDag);
                var anti = GaussianRationalMatrix.Add(GaussianRationalMatrix.Multiply(dagOp, x), GaussianRationalMatrix.Multiply(x, dagOp));
                result = GaussianRationalMatrix.Add(result, GaussianRationalMatrix.Scale(sandwich, r));
                result = GaussianRationalMatrix.Subtract(result, GaussianRationalMatrix.Scale(anti, r * half));
            }
            return result;
        }

        if (drive == DriveKind.ReturnJump)
        {
            int Ket(int site) => 1 << (n - 1 - site);                        // the excitation on that site
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++)
                {
                    var unit = GaussianRationalMatrix.Zero(dim);
                    unit[Ket(a), Ket(b)] = One;
                    var got = Apply(unit, adjoint: false);
                    var want = GaussianRationalMatrix.Zero(dim);
                    for (int a2 = 0; a2 < n; a2++)
                        for (int b2 = 0; b2 < n; b2++) want[Ket(a2), Ket(b2)] = g[Idx(a2, b2), Idx(a, b)];
                    if (!GaussianRationalMatrix.AreEqual(got, want)) return false;
                }
            return true;
        }

        var c = new GaussianRational[n][,];
        for (int l = 0; l < n; l++)                                          // Jordan-Wigner: c_l = Z_1…Z_{l−1} a_l
        {
            var ops = new List<(int, GaussianRational[,])>();
            for (int k = 0; k < l; k++) ops.Add((k, PauliZ));
            ops.Add((l, Lower));
            c[l] = SiteOp(n, ops.ToArray());
        }
        var o = new GaussianRational[n, n][,];
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++) o[a, b] = GaussianRationalMatrix.Multiply(GaussianRationalMatrix.Adjoint(c[b]), c[a]);
        var identity = GaussianRationalMatrix.Identity(dim);
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
            {
                var got = Apply(o[a, b], adjoint: true);
                var want = GaussianRationalMatrix.Scale(identity, source[Idx(a, b)]);
                for (int a2 = 0; a2 < n; a2++)
                    for (int b2 = 0; b2 < n; b2++)
                    {
                        var v = g[Idx(a, b), Idx(a2, b2)];
                        if (!v.IsZero) want = GaussianRationalMatrix.Add(want, GaussianRationalMatrix.Scale(o[a2, b2], v));
                    }
                if (!GaussianRationalMatrix.AreEqual(got, want)) return false;
            }
        return true;
    }

    // ------------------------------------------------------------------------------------------------------
    // IInspectable
    // ------------------------------------------------------------------------------------------------------

    private string DriveName => Drive == DriveKind.ReturnJump ? "return jump" : "two baths";
    private static string List(IEnumerable<BigRational> xs) => "(" + string.Join(", ", xs) + ")";

    public string DisplayName =>
        $"OneRatioSteadyCurrentWitness ({DriveName}, N={N}, τ={Tau}, J={J}, drive rate {Rate})";

    public string Summary
    {
        get
        {
            var r = OneRatio;
            return $"steps = τ·widths on every bond: current {r.Current} {(CurrentIsHoppingValue ? "==" : "≠")} hopping value " +
                   $"{r.HoppingValue}; far entries not zero: {r.FarEntriesNotZero} of {r.FarEntries}; neighbour entries " +
                   $"{(NeighbourEntriesAreClosedForm ? "all" : "NOT all")} (τ + i)·η/(4J); control with the ratio τ + 1 on bond 1: " +
                   $"far entries not zero {Control.FarEntriesNotZero} (must be > 0), current {(ControlCurrentDiffers ? "≠" : "==")} " +
                   $"hopping value ({(Drive == DriveKind.TwoBaths ? "must lie above it" : "read only")}); " +
                   $"bridge at N = 3 {(BridgeHolds ? "holds" : "FAILS")}. " +
                   (AllHold ? "ALL HOLD, exact over ℚ(i)." : "SOMETHING FAILS.");
        }
    }

    public IEnumerable<IInspectable> Children
    {
        get
        {
            var r = OneRatio;
            var c = Control;
            yield return new InspectableNode(
                displayName: "the chain",
                summary: $"H = J·Σ(XX + YY) + Σ h_n Z_n with J = {J} and fields h = {List(Fields)}; dephasing rates γ = {List(Gamma)}; " +
                         $"{DriveName} at rate {Rate}; pair widths W = {List(Widths)} (2(γ_n + γ_(n+1)) plus the drive's share); " +
                         $"steps D_n = 2(h_(n+1) − h_n) = τ·W_n with τ = {Tau}.",
                provenance: NodeProvenance.Live);
            yield return new InspectableNode(
                displayName: "the bridge (N = 3, the full 8-dimensional space)",
                summary: "the Lindbladian built from Pauli matrices, with unequal couplings, fields and rates, against the " +
                         $"equations of the 3 × 3 matrix, nine operator images compared entry by entry with ==: {(BridgeHolds ? "MATCH" : "MISMATCH")}; the same with the pair width " +
                         $"written γ_a + γ_b: {(BridgeFailsWithWrongWidth ? "fails, as it must" : "PASSES, which it must not")}.",
                provenance: NodeProvenance.Live);
            yield return new InspectableNode(
                displayName: "the current",
                summary: $"from the exact steady state of the {N * N} equations (elimination over ℚ(i), the closed form not used): " +
                         $"η = {r.Current}; the hopping value (bonds k_n = 8J²W_n/(W_n² + D_n²) in series) = {r.HoppingValue}: " +
                         (CurrentIsHoppingValue ? "EQUAL." : "NOT EQUAL."),
                provenance: NodeProvenance.Live);
            yield return new InspectableNode(
                displayName: "the far entries",
                summary: $"entries ρ_ab with |a − b| ≥ 2 that are not zero: {r.FarEntriesNotZero} of {r.FarEntries}. " +
                         (NoFarEntry ? "The one-body matrix ρ_ab = ⟨c_b†c_a⟩ holds nothing beyond nearest neighbours." : "FAR ENTRIES PRESENT."),
                provenance: NodeProvenance.Live);
            yield return new InspectableNode(
                displayName: "the neighbour entries",
                summary: $"ρ_(n,n+1) on the bonds: {string.Join("; ", r.NeighbourEntries)}; against (τ + i)·η/(4J), sign included: " +
                         (NeighbourEntriesAreClosedForm ? "EQUAL on every bond." : "NOT EQUAL."),
                provenance: NodeProvenance.Live);
            yield return new InspectableNode(
                displayName: "the occupations",
                summary: $"p = {List(r.Occupations)}; steps p_n − p_(n+1) against η·(1 + τ²)·W_n/(8J²): " +
                         (OccupationStepsAreClosedForm ? "EQUAL on every bond." : "NOT EQUAL."),
                provenance: NodeProvenance.Live);
            yield return new InspectableNode(
                displayName: "the control (the ratio τ + 1 on bond 1)",
                summary: $"the same chain with one more width added to the step of its first bond: far entries not zero " +
                         $"{c.FarEntriesNotZero} of {c.FarEntries}" +
                         (c.FarEntriesNotZero > 0 ? ", as two ratios require" : ": NONE, WHICH TWO RATIOS FORBID") +
                         $"; current {c.Current}, hopping value {c.HoppingValue}: " +
                         (Drive == DriveKind.TwoBaths
                             ? ((c.Current - c.HoppingValue).Sign > 0
                                 ? "the current lies above, as it must between two baths."
                                 : "THE CURRENT DOES NOT LIE ABOVE, WHICH IT MUST BETWEEN TWO BATHS.")
                             : (ControlCurrentDiffers
                                 ? "they differ here; with the return jump that is a reading, not a requirement."
                                 : "they are equal here, which the return jump allows off one ratio.")),
                provenance: NodeProvenance.Live);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}
