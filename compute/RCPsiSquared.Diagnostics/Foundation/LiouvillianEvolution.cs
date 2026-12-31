using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.BlockSpectrum;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>v(t) = e^{Lt}·v(0) = R·e^{Λt}·R⁻¹·v(0), block by block: the nonzero pattern of L splits the entries of ρ into
/// parts that never feed each other (for a Hamiltonian that keeps the excitation number, the pairs of excitation
/// numbers of row and column), and a part the start does not touch stays 0. Only the touched parts are solved with
/// their vectors; one excitation at N = 6 needs a block of 36 rows in place of 4096.</summary>
internal sealed class LiouvillianEvolution
{
    private readonly ComplexMatrix _l;
    private readonly List<int[]> _resting = new();
    private readonly List<(int[] Rows, ComplexMatrix R, ComplexVector Lambda, ComplexVector C0)> _moving = new();

    public LiouvillianEvolution(ComplexMatrix l, ComplexVector start)
    {
        _l = l;
        foreach (var rows in Parts(l))
        {
            var v = ComplexVector.Build.Dense(rows.Length, i => start[rows[i]]);
            if (v.All(z => z == Complex.Zero)) { _resting.Add(rows); continue; }
            var evd = Block(rows).Evd();
            _moving.Add((rows, evd.EigenVectors, evd.EigenValues, evd.EigenVectors.Solve(v)));
        }
    }

    public ComplexVector At(double t)
    {
        var v = ComplexVector.Build.Dense(_l.RowCount);
        foreach (var (rows, r, lambda, c0) in _moving)
        {
            var part = r * ComplexVector.Build.Dense(rows.Length, i => Complex.Exp(lambda[i] * t) * c0[i]);
            for (int i = 0; i < rows.Length; i++) v[rows[i]] = part[i];
        }
        return v;
    }

    /// <summary>All eigenvalues of L, in no particular order.</summary>
    public Complex[] Eigenvalues() => _moving.SelectMany(m => m.Lambda)
        .Concat(SpectrumEnsemble.Solve(_resting.Count, i => LiouvillianBlockSpectrum.EigenvaluesOnly(Block(_resting[i]))).SelectMany(e => e))
        .ToArray();

    private ComplexMatrix Block(int[] rows) => ComplexMatrix.Build.Dense(rows.Length, rows.Length, (i, j) => _l[rows[i], rows[j]]);

    /// <summary>The connected parts of the pattern of nonzero entries, each with its rows ascending.</summary>
    internal static IEnumerable<int[]> Parts(ComplexMatrix l)
    {
        int n = l.RowCount;
        var parent = Enumerable.Range(0, n).ToArray();
        int Root(int i)
        {
            while (parent[i] != i) i = parent[i] = parent[parent[i]];
            return i;
        }
        for (int c = 0; c < n; c++)
            for (int r = 0; r < n; r++)
                if (r != c && l[r, c] != Complex.Zero) parent[Root(r)] = Root(c);
        return Enumerable.Range(0, n).GroupBy(Root).Select(g => g.ToArray()).ToList();
    }
}
