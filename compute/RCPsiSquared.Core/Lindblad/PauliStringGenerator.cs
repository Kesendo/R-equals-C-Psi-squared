using System.Numerics;
using System.Runtime.InteropServices;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Core.Lindblad;

/// <summary>The generator of <see cref="PauliDephasingDissipator"/>, L = −i[H, ·] + Σ_l γ_l (P_l ρ P_l − ρ) with one
/// letter P at every site, read on the Pauli strings instead of on ket and bra.
///
/// <para>There it is sparse, and every entry is known without a sum. A string S of H with coefficient h takes a string A
/// that commutes with it to nothing and one that anticommutes to the single string S·A, with −2i·h times the phase of the
/// product, which is ±2h. The dephasing is diagonal: −2·Σγ_l over the sites where A carries a letter that anticommutes
/// with P.</para>
///
/// <para>So the strings fall apart by themselves. From A only the products of A with strings of H are reached, at most 2^r
/// of them for r independent strings, and <see cref="Blocks"/> lists what is really connected. The spectrum of L is the
/// spectra of the blocks: at N = 5 a chain of two three-letter templates has six strings, hence blocks of at most 64 rows
/// in place of one matrix of 1024.</para></summary>
public sealed class PauliStringGenerator
{
    private readonly (PauliMask String, Complex Coefficient)[] _strings;
    private readonly double[] _rate;                     // of each string, at index x + (z << N)
    private readonly PauliLetter _letter;
    private int[][]? _blocks;

    public int N { get; }

    /// <summary>The number of Pauli strings, 4^N.</summary>
    public int Dimension => _rate.Length;

    /// <param name="hamiltonian">H as strings with coefficients; equal strings add up, the identity does nothing.</param>
    public PauliStringGenerator(int n, IEnumerable<(PauliMask String, Complex Coefficient)> hamiltonian,
        IReadOnlyList<double> gammaPerSite, PauliLetter dephaseLetter = PauliLetter.Z)
    {
        if (n < 1 || n > 12) throw new ArgumentOutOfRangeException(nameof(n), n, "1 to 12 sites");
        if (dephaseLetter == PauliLetter.I) throw new ArgumentException("dephase_letter must be one of X, Y, Z.", nameof(dephaseLetter));
        if (gammaPerSite.Count != n)
            throw new ArgumentException($"gamma list has length {gammaPerSite.Count}, expected N={n}", nameof(gammaPerSite));
        N = n;
        _letter = dephaseLetter;
        _strings = hamiltonian.GroupBy(t => t.String)
            .Select(g => (g.Key, g.Aggregate(Complex.Zero, (sum, t) => sum + t.Coefficient)))
            .Where(t => !t.Key.IsIdentity && t.Item2 != Complex.Zero).ToArray();
        if (_strings.Any(t => ((t.String.X | t.String.Z) >> n) != 0))
            throw new ArgumentException($"a string of H reaches beyond site {n - 1}", nameof(hamiltonian));

        _rate = new double[1 << (2 * n)];
        for (int a = 0; a < _rate.Length; a++)
            for (int l = 0; l < n; l++)
                if (!PauliMask.Commute(At(a), LetterAt(l))) _rate[a] -= 2.0 * gammaPerSite[l];
    }

    /// <summary>The sets of strings L never leaves, each in ascending order of index.</summary>
    public IReadOnlyList<IReadOnlyList<int>> Blocks => _blocks ??= FindBlocks();

    /// <summary>The 4^N eigenvalues, block after block.</summary>
    public Complex[] Eigenvalues()
    {
        bool real = _strings.All(t => t.Coefficient.Imaginary == 0.0);
        var place = new int[Dimension];                  // of a string within its block
        var values = new List<Complex>(Dimension);
        foreach (var block in _blocks ??= FindBlocks())
        {
            int m = block.Length;
            if (m == 1) { values.Add(_rate[block[0]]); continue; }
            for (int i = 0; i < m; i++) place[block[i]] = i;
            var matrix = new Complex[m * m];
            for (int col = 0; col < m; col++)
            {
                matrix[col * m + col] = _rate[block[col]];
                foreach (var (s, h) in _strings)
                    if (Hop(s, h, block[col]) is (var row, var value)) matrix[col * m + place[row]] = value;
            }
            values.AddRange(real ? RealEigenvalues(matrix, m) : MklDirect.EigenvaluesOnlyRaw(matrix, m));
        }
        return values.ToArray();
    }

    /// <summary>‖M‖_F of the palindrome residual M = Π·L·Π⁻¹ + L + 2σ (<see cref="PalindromeResidual"/>), Π being the mirror
    /// of the dephasing letter. Π moves every string by one and the same string, so the two hops of a string of H meet in
    /// the same entries and no two strings share one.</summary>
    public double PalindromeResidualNorm(double sigmaGamma)
    {
        var image = new int[Dimension];
        var phase = new Complex[Dimension];
        for (int a = 0; a < Dimension; a++)
        {
            var mask = At(a);
            ulong x = 0, z = 0;
            var p = Complex.One;
            for (int l = 0; l < N; l++)
            {
                var (letter, turn) = PiOperator.ActOnLetter(mask.Letter(l), _letter);
                x |= (ulong)letter.BitA() << l;
                z |= (ulong)letter.BitB() << l;
                p *= turn;
            }
            (image[a], phase[a]) = (Index(new PauliMask(x, z)), p);
        }

        double sum = 0;
        for (int a = 0; a < Dimension; a++)
        {
            int c = image[a];
            double diagonal = _rate[a] + _rate[c] + 2.0 * sigmaGamma;
            sum += diagonal * diagonal;
            foreach (var (s, h) in _strings)
            {
                var entry = Complex.Zero;
                if (Hop(s, h, a) is (var row, var value)) entry += phase[row] * value * Complex.Conjugate(phase[a]);
                if (Hop(s, h, c) is (_, var there)) entry += there;
                sum += entry.Real * entry.Real + entry.Imaginary * entry.Imaginary;
            }
        }
        return Math.Sqrt(sum);
    }

    /// <summary>Where the string s with coefficient h takes the string at an index, and with what entry; null where the
    /// two commute.</summary>
    private (int Row, Complex Value)? Hop(PauliMask s, Complex h, int a)
    {
        var mask = At(a);
        if (PauliMask.Commute(s, mask)) return null;
        var (product, power) = PauliMask.Multiply(s, mask);
        return (Index(product), power == 1 ? 2.0 * h : -2.0 * h);       // −2i·h·i^power, power 1 or 3
    }

    private int[][] FindBlocks()
    {
        var parent = Enumerable.Range(0, Dimension).ToArray();
        int Root(int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; }
        for (int a = 0; a < Dimension; a++)
            foreach (var (s, h) in _strings)
                if (Hop(s, h, a) is (var row, _)) parent[Root(row)] = Root(a);
        return Enumerable.Range(0, Dimension).GroupBy(Root).Select(g => g.ToArray()).ToArray();
    }

    private static Complex[] RealEigenvalues(Complex[] matrix, int m)
    {
        var values = Array.ConvertAll(matrix, z => z.Real);
        var pin = GCHandle.Alloc(values, GCHandleType.Pinned);
        try { return MklDirect.RealEigenvaluesOnlyNative(pin.AddrOfPinnedObject(), m); }
        finally { pin.Free(); }
    }

    private PauliMask LetterAt(int site) => new((ulong)_letter.BitA() << site, (ulong)_letter.BitB() << site);

    private PauliMask At(int index) => new((ulong)index & ((1UL << N) - 1), (ulong)index >> N);

    private int Index(PauliMask mask) => (int)(mask.X | (mask.Z << N));
}
