using System.Numerics;

namespace RCPsiSquared.Core.Numerics;

/// <summary>A square complex matrix whose nonzeros lie within <see cref="Lower"/> places below and <see cref="Upper"/>
/// places above the diagonal, stored by its band alone, in the layout LAPACK's band LU takes: (row, col) at
/// col·(2·Lower + Upper + 1) + Lower + Upper + row − col, the first Lower places of each column free for the fill that
/// row exchanges bring.
///
/// <para>Memory n·(2·Lower + Upper + 1) in place of n², and a factorisation in about n·Lower·(Lower + Upper) steps in
/// place of n³. The pivoting is that of the dense LU: the row exchanged in is the largest of its column.</para></summary>
public sealed class ComplexBandMatrix
{
    private readonly Complex[] _band;
    private readonly int _leading;

    public int Size { get; }
    public int Lower { get; }
    public int Upper { get; }

    public ComplexBandMatrix(int size, int lower, int upper)
    {
        (Size, Lower, Upper) = (size, lower, upper);
        _leading = 2 * lower + upper + 1;
        _band = new Complex[(long)_leading * size];
    }

    private ComplexBandMatrix(ComplexBandMatrix source)
    {
        (Size, Lower, Upper, _leading) = (source.Size, source.Lower, source.Upper, source._leading);
        _band = (Complex[])source._band.Clone();
    }

    /// <summary>Adds a value to one entry; throws outside the band.</summary>
    public void Add(int row, int col, Complex value)
    {
        if (row - col > Lower || col - row > Upper)
            throw new ArgumentOutOfRangeException(nameof(row), $"({row}, {col}) lies outside the band ({Lower} below, {Upper} above).");
        _band[Index(row, col)] += value;
    }

    /// <summary>A·v.</summary>
    public Complex[] Multiply(Complex[] v)
    {
        var result = new Complex[Size];
        for (int col = 0; col < Size; col++)
            for (int row = Math.Max(0, col - Upper); row <= Math.Min(Size - 1, col + Lower); row++)
                result[row] += _band[Index(row, col)] * v[col];
        return result;
    }

    /// <summary>The LU factors of A − shift·1, for repeated solves; A itself stays.</summary>
    public Factors FactorizeShifted(Complex shift)
    {
        var shifted = new ComplexBandMatrix(this);
        for (int i = 0; i < Size; i++) shifted._band[shifted.Index(i, i)] -= shift;
        var pivots = new int[Size];
        MklDirect.BandLuFactorizeRaw(shifted._band, Size, Lower, Upper, pivots);
        return new Factors(shifted, pivots);
    }

    private long Index(int row, int col) => (long)col * _leading + Lower + Upper + row - col;

    /// <summary>LU factors of a band matrix.</summary>
    public sealed class Factors
    {
        private readonly ComplexBandMatrix _lu;
        private readonly int[] _pivots;

        internal Factors(ComplexBandMatrix lu, int[] pivots) => (_lu, _pivots) = (lu, pivots);

        /// <summary>Solves A·x = b, or A†·x = b, in place.</summary>
        public void Solve(Complex[] b, bool conjugateTranspose) =>
            MklDirect.BandLuSolveRaw(_lu._band, _lu.Size, _lu.Lower, _lu.Upper, _pivots, b, conjugateTranspose);
    }
}
