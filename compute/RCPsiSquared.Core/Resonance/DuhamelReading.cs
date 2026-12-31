using System.Numerics;

namespace RCPsiSquared.Core.Resonance;

/// <summary>K_b(t) = 2·Re⟨ρ(t)|S|∂ρ/∂J_b⟩ at one Q, with everything that does not depend on t computed once.
///
/// <para>In the eigenbasis L = R·diag(λ)·R⁻¹, with c0 = R⁻¹·ρ(0), X_b = R⁻¹·M_b·R and e_k = e^(λ_k t), Duhamel gives
/// ∂ρ/∂J_b = R·f with f_r = Σ_c w_rc·(e_c − e_r)/δ_rc, w_rc = X_b[r,c]·c0_c, δ_rc = λ_c − λ_r. The gaps δ carry no t, so
/// for the pairs that lie apart P[r,c] = w_rc/δ_rc is a fixed table and p_r its row sum. For the pairs that lie close
/// (|δ|·t ≤ ¼ in the whole window) that split would subtract large near-equal numbers; there the quotient is taken as
/// its series e_r·Σ_m δ^m·t^(m+1)/(m+1)!, which subtracts nothing and holds at δ = 0 too, and what is fixed is the row
/// sum q_rm of w·δ^m/(m+1)!. Then
/// <code>
/// f_r(t) = Σ_c P[r,c]·e_c + e_r·(Σ_m q_rm·t^(m+1) − p_r)
/// K_b(t) = 2·Re Σ_r y_r(t)·f_r(t),   y(t) = ρ(t)†·S·R = (e ⊙ c0)†·G,   G = R†·S·R.
/// </code>
/// One t costs one pass over G (shared by all bonds) and one over the bond's P: two tables, no division, and no
/// native call from inside the parallel Q loop.</para>
///
/// <para>One instance serves one thread; <see cref="LoadPoint"/> and <see cref="LoadBond"/> refill it.</para></summary>
internal sealed class DuhamelReading
{
    private const double CloseGapTimesT = 0.25;
    private const int SeriesTerms = 12;                         // ¼^12/13! < 1e-17

    private readonly int _dim;
    private readonly Complex[] _eigenvalues, _c0;
    private readonly double[] _gRe, _gIm;                       // Gᵀ, row-major: row r holds G[·, r]
    private readonly double[] _pRe, _pIm;                       // P of the loaded bond, row-major
    private readonly Complex[] _rowSum, _close;                 // p_r, and q_rm at [r·SeriesTerms + m]
    private double[] _tGrid = [];
    private State[] _atGrid = [];
    private readonly State _atOne;

    /// <summary>e(t) and y(t) for one t.</summary>
    private sealed class State(int dim)
    {
        public double T;
        public readonly double[] ERe = new double[dim], EIm = new double[dim];
        public readonly double[] YRe = new double[dim], YIm = new double[dim];
        public readonly double[] URe = new double[dim], UIm = new double[dim];   // conj(e ⊙ c0)
    }

    public DuhamelReading(int dim)
    {
        _dim = dim;
        _eigenvalues = new Complex[dim];
        _c0 = new Complex[dim];
        (_gRe, _gIm) = (new double[dim * dim], new double[dim * dim]);
        (_pRe, _pIm) = (new double[dim * dim], new double[dim * dim]);
        (_rowSum, _close) = (new Complex[dim], new Complex[dim * SeriesTerms]);
        _atOne = new State(dim);
    }

    /// <summary>Loads one Q: the eigenvalues, c0 = R⁻¹·ρ(0), G = R†·S·R column-major, and the seed grid.</summary>
    public void LoadPoint(ReadOnlySpan<Complex> eigenvalues, ReadOnlySpan<Complex> c0, ReadOnlySpan<Complex> gColumnMajor,
        double[] tGrid)
    {
        eigenvalues.CopyTo(_eigenvalues);
        c0.CopyTo(_c0);
        for (int i = 0; i < gColumnMajor.Length; i++) (_gRe[i], _gIm[i]) = (gColumnMajor[i].Real, gColumnMajor[i].Imaginary);

        if (_atGrid.Length != tGrid.Length) _atGrid = Enumerable.Range(0, tGrid.Length).Select(_ => new State(_dim)).ToArray();
        _tGrid = tGrid;
        for (int i = 0; i < tGrid.Length; i++) SetTime(_atGrid[i], tGrid[i]);
        for (int r = 0; r < _dim; r++)
            foreach (var s in _atGrid) (s.YRe[r], s.YIm[r]) = RowTimes(_gRe, _gIm, r, s.URe, s.UIm);
    }

    /// <summary>Loads one bond: X_b = R⁻¹·M_b·R, column-major.</summary>
    public void LoadBond(ReadOnlySpan<Complex> xColumnMajor)
    {
        Array.Clear(_rowSum);
        Array.Clear(_close);
        double closeGap = CloseGapTimesT / _tGrid.Max();
        for (int c = 0; c < _dim; c++)
            for (int r = 0; r < _dim; r++)
            {
                Complex w = xColumnMajor[c * _dim + r] * _c0[c];
                Complex gap = _eigenvalues[c] - _eigenvalues[r];
                Complex p = Complex.Zero;
                if (gap.Magnitude > closeGap) _rowSum[r] += p = w / gap;
                else
                    for (int m = 0; m < SeriesTerms; m++)
                    {
                        w /= m + 1;
                        _close[r * SeriesTerms + m] += w;
                        w *= gap;
                    }
                (_pRe[r * _dim + c], _pIm[r * _dim + c]) = (p.Real, p.Imaginary);
            }
    }

    /// <summary>The largest |K_b| of the loaded bond on the seed grid, and where it sits.</summary>
    public (int Index, double KAbs) GridMaximum()
    {
        var sums = new double[_tGrid.Length];
        for (int r = 0; r < _dim; r++)
            for (int i = 0; i < _tGrid.Length; i++) sums[i] += RowOfK(_atGrid[i], r);

        var (index, best) = (0, 0.0);
        for (int i = 0; i < sums.Length; i++)
            if (2.0 * Math.Abs(sums[i]) > best) (index, best) = (i, 2.0 * Math.Abs(sums[i]));
        return (index, best);
    }

    /// <summary>|K_b(t)| of the loaded bond at any t.</summary>
    public double KAbs(double t)
    {
        SetTime(_atOne, t);
        double sum = 0.0;
        for (int r = 0; r < _dim; r++)
        {
            (_atOne.YRe[r], _atOne.YIm[r]) = RowTimes(_gRe, _gIm, r, _atOne.URe, _atOne.UIm);
            sum += RowOfK(_atOne, r);
        }
        return 2.0 * Math.Abs(sum);
    }

    private void SetTime(State s, double t)
    {
        s.T = t;
        for (int k = 0; k < _dim; k++)
        {
            Complex e = Complex.Exp(_eigenvalues[k] * t);
            Complex u = Complex.Conjugate(e * _c0[k]);
            (s.ERe[k], s.EIm[k], s.URe[k], s.UIm[k]) = (e.Real, e.Imaginary, u.Real, u.Imaginary);
        }
    }

    /// <summary>Re(y_r·f_r).</summary>
    private double RowOfK(State s, int r)
    {
        var (re, im) = RowTimes(_pRe, _pIm, r, s.ERe, s.EIm);
        Complex series = Complex.Zero;
        for (int m = SeriesTerms - 1; m >= 0; m--) series = (series + _close[r * SeriesTerms + m]) * s.T;
        Complex f = new Complex(re, im) + (series - _rowSum[r]) * new Complex(s.ERe[r], s.EIm[r]);
        return s.YRe[r] * f.Real - s.YIm[r] * f.Imaginary;
    }

    /// <summary>Σ_c A[r,c]·v_c for a row-major A held as separate real and imaginary parts.</summary>
    private (double Re, double Im) RowTimes(double[] aRe, double[] aIm, int r, double[] vRe, double[] vIm)
    {
        ReadOnlySpan<double> ar = aRe.AsSpan(r * _dim, _dim), ai = aIm.AsSpan(r * _dim, _dim);
        ReadOnlySpan<double> vr = vRe.AsSpan(0, _dim), vi = vIm.AsSpan(0, _dim);
        int width = Vector<double>.Count, c = 0;
        var (sumRe, sumIm) = (Vector<double>.Zero, Vector<double>.Zero);
        for (; c <= _dim - width; c += width)
        {
            var (xr, xi) = (new Vector<double>(ar[c..]), new Vector<double>(ai[c..]));
            var (wr, wi) = (new Vector<double>(vr[c..]), new Vector<double>(vi[c..]));
            sumRe += xr * wr - xi * wi;
            sumIm += xr * wi + xi * wr;
        }
        var (re, im) = (Vector.Sum(sumRe), Vector.Sum(sumIm));
        for (; c < _dim; c++)
        {
            re += ar[c] * vr[c] - ai[c] * vi[c];
            im += ar[c] * vi[c] + ai[c] * vr[c];
        }
        return (re, im);
    }
}
