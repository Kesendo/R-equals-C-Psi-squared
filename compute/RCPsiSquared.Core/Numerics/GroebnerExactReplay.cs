using System.Numerics;
using System.Runtime.InteropServices;

namespace RCPsiSquared.Core.Numerics;

/// <summary>The exact half of a modular Gröbner run: the steps a <see cref="GroebnerTraceModP"/> took, repeated over
/// ℚ(i) on the exact inputs, every replayed polynomial made monic. Every step is an ideal operation (an
/// S-polynomial, a reduction f ↦ f − a·u·g, a nonzero scaling), so every polynomial the replay produces lies in the
/// ideal the exact inputs generate, whatever the prime did; when the replayed unit comes out a nonzero constant,
/// 1 ∈ I over ℚ(i) and the variety is empty over ℂ. That is a proof by construction and needs no Gröbner criterion.
///
/// <para>What the prime can spoil is only the route: where p divides a coefficient that is not zero exactly, the
/// exact polynomial has a term the modular one lacks, and later steps aimed at the modular leading terms would
/// miss. The replay therefore checks after every polynomial that, written with Gaussian integers and no common
/// integer divisor, it has the modular one's support and reduces to a nonzero multiple of it modulo p. (A common
/// factor in Z[i] may stay in and vanish modulo p, so a prime can also be set aside at which the monic polynomial is
/// integral.) A mismatch is reported, never papered over, and the caller tries another prime. Only the ancestors of the targets are replayed. The coefficients met are those of
/// the polynomials along the trace's route, so their size is the route's (see the strategy note on the trace).</para></summary>
public static class GroebnerExactReplay
{
    /// <summary>The outcome: whether the replay proved 1 ∈ I over ℚ(i) (the unit came out a nonzero constant, monic
    /// so 1), how many trace polynomials were replayed, the largest numerator or denominator of the replayed monic
    /// polynomials in bits (not of the intermediate sums inside a reduction), and where it stopped if it did.</summary>
    public sealed record Result(bool ProvesUnit, int Replayed, long MaxBits, string? Mismatch);

    public static Result ReplayUnit(GroebnerTraceModP trace, IReadOnlyList<Dictionary<PackedMonomial, GaussianInteger>> exactInputs, GaussianModP field)
    {
        if (trace.UnitIndex < 0) return new Result(false, 0, 0, "the modular run reached no constant");
        if (field.P != trace.P) throw new ArgumentException("the field's prime is not the trace's");
        var (exact, replayed, maxBits, mismatch0) = Replay(trace, new[] { trace.UnitIndex }, exactInputs, field);
        if (mismatch0 is not null) return new Result(false, replayed, maxBits, mismatch0);
        var unit = exact[trace.UnitIndex];
        if (unit.Terms.Count != 1 || !unit.Terms.ContainsKey(PackedMonomial.One))
            return new Result(false, replayed, maxBits, "the replayed unit is not a constant");
        return new Result(true, replayed, maxBits, null);
    }

    /// <summary>A monic polynomial over ℚ(i), written as Terms / Lead with Gaussian-integer terms, Lead a positive
    /// integer (the leading term's own coefficient) and no integer above 1 dividing them all.</summary>
    private sealed record Monic(Dictionary<PackedMonomial, GaussianInteger> Terms, BigInteger Lead);

    /// <summary>The exact monic polynomials of the trace indices the targets depend on (the targets included),
    /// each checked against its modular image; a mismatch stops the replay and is returned. Between the inputs and a
    /// monic result a polynomial is carried up to an integer factor, so no step reduces a fraction.</summary>
    private static (Dictionary<int, Monic> Exact, int Replayed, long MaxBits, string? Mismatch) Replay(
        GroebnerTraceModP trace, IReadOnlyList<int> targets, IReadOnlyList<Dictionary<PackedMonomial, GaussianInteger>> exactInputs,
        GaussianModP field)
    {
        var exact = new Dictionary<int, Monic>();
        long maxBits = 0;
        int replayed = 0;
        foreach (int k in trace.Ancestors(targets))
        {
            var o = trace.Origins[k];
            Dictionary<PackedMonomial, GaussianInteger> f;
            if (o.Input >= 0) f = new(exactInputs[o.Input]);
            else if (o.Right < 0) f = new(exact[o.Left].Terms);
            else f = SPolynomial(exact[o.Left], trace.Polynomials[o.Left].Lead, exact[o.Right], trace.Polynomials[o.Right].Lead);
            long grown = 0;                                     // bits multiplied in since the content was last taken out
            foreach (var step in o.Steps)
            {
                var g = exact[step.Reductor];                   // lead at the modular lead
                var target = step.Multiplier * trace.Polynomials[step.Reductor].Lead;
                if (!f.TryGetValue(target, out var a)) continue;
                // f ↦ f − (a/Lead)·u·g, times Lead/h with h = gcd(a, Lead)
                var h = BigInteger.GreatestCommonDivisor(Content(a), g.Lead);
                Subtract(f, g.Lead / h, new GaussianInteger(a.Re / h, a.Im / h), step.Multiplier, g.Terms);
                grown += (long)(g.Lead / h).GetBitLength();
                if (grown > 256) { TakeOutContent(f, BigInteger.Zero); grown = 0; }
            }
            TakeOutContent(f, BigInteger.Zero);
            string? mismatch = Compare(f, trace.Polynomials[k], field);
            if (mismatch is not null) return (exact, replayed + 1, maxBits, $"trace polynomial {k}: {mismatch}");
            var monic = exact[k] = MakeMonic(f, trace.Polynomials[k].Lead);
            foreach (var v in monic.Terms.Values)
                maxBits = Math.Max(maxBits, Math.Max(Bits(v.Re, monic.Lead), Bits(v.Im, monic.Lead)));
            replayed++;
        }
        return (exact, replayed, maxBits, null);
    }

    /// <summary>The longer of numerator and denominator of n/d in lowest terms, in bits.</summary>
    private static long Bits(BigInteger n, BigInteger d)
    {
        var h = BigInteger.GreatestCommonDivisor(n, d);
        return Math.Max((long)(BigInteger.Abs(n) / h).GetBitLength(), (long)(d / h).GetBitLength());
    }

    private static BigInteger Content(GaussianInteger z) => BigInteger.GreatestCommonDivisor(z.Re, z.Im);

    /// <summary>f ↦ scale·f − factor·u·g, in place.</summary>
    private static void Subtract(Dictionary<PackedMonomial, GaussianInteger> f, BigInteger scale, GaussianInteger factor,
        PackedMonomial u, Dictionary<PackedMonomial, GaussianInteger> g)
    {
        if (!scale.IsOne)
            foreach (var m in f.Keys)
            {
                ref var v = ref CollectionsMarshal.GetValueRefOrNullRef(f, m);
                v = new GaussianInteger(v.Re * scale, v.Im * scale);
            }
        foreach (var (m, c) in g)
        {
            var t = u * m;
            ref var v = ref CollectionsMarshal.GetValueRefOrAddDefault(f, t, out _);
            v -= factor * c;
            if (v.Equals(GaussianInteger.Zero)) f.Remove(t);
        }
    }

    /// <summary>Divide f and <paramref name="with"/> by the largest integer dividing every part of them; returns the
    /// divided <paramref name="with"/>.</summary>
    private static BigInteger TakeOutContent(Dictionary<PackedMonomial, GaussianInteger> f, BigInteger with)
    {
        var h = BigInteger.Abs(with);
        foreach (var v in f.Values)
        {
            h = BigInteger.GreatestCommonDivisor(BigInteger.GreatestCommonDivisor(h, v.Re), v.Im);
            if (h.IsOne) return with;
        }
        if (h.IsZero) return with;
        foreach (var m in f.Keys)
        {
            ref var v = ref CollectionsMarshal.GetValueRefOrNullRef(f, m);
            v = new GaussianInteger(v.Re / h, v.Im / h);
        }
        return with / h;
    }

    private static Monic MakeMonic(Dictionary<PackedMonomial, GaussianInteger> f, PackedMonomial lead)
    {
        var l = f[lead];
        var conjugate = l.Im.IsZero ? new GaussianInteger(l.Re.Sign, 0) : new GaussianInteger(l.Re, -l.Im);
        foreach (var m in f.Keys)
        {
            ref var v = ref CollectionsMarshal.GetValueRefOrNullRef(f, m);
            v *= conjugate;
        }
        return new Monic(f, TakeOutContent(f, (l * conjugate).Re));
    }

    private static Dictionary<PackedMonomial, GaussianInteger> SPolynomial(Monic f, PackedMonomial lf, Monic g, PackedMonomial lg)
    {
        // S = (L/lf)·f − (L/lg)·g, times the least common multiple of the two leading integers
        var lcm = PackedMonomial.Lcm(lf, lg);
        var uf = lf.DivideInto(lcm); var ug = lg.DivideInto(lcm);
        var h = BigInteger.GreatestCommonDivisor(f.Lead, g.Lead);
        var s = new Dictionary<PackedMonomial, GaussianInteger>(f.Terms.Count + g.Terms.Count);
        foreach (var (m, c) in f.Terms) s[uf * m] = c;
        Subtract(s, g.Lead / h, new GaussianInteger(f.Lead / h, 0), ug, g.Terms);
        return s;
    }

    /// <summary>Whether the exact f, its integer content taken out, has the modular polynomial's support and reduces to a
    /// nonzero multiple of it.</summary>
    private static string? Compare(Dictionary<PackedMonomial, GaussianInteger> f, ModPPolynomial modular, GaussianModP field)
    {
        if (f.Count != modular.Count) return $"{f.Count} exact terms against {modular.Count} modulo p";
        long lambda = -1;
        for (int k = 0; k < modular.Count; k++)
        {
            if (!f.TryGetValue(modular.Monomials[k], out var c)) return $"monomial {modular.Monomials[k]} missing in the exact polynomial";
            long r = field.Map(c);
            if (k == 0)
            {
                if (r == 0) return "the exact leading coefficient vanishes modulo p";
                lambda = field.Mul(r, field.Inverse(modular.Coefficients[0]));
            }
            if (r != field.Mul(lambda, modular.Coefficients[k])) return "the exact polynomial is not a multiple of the modular one modulo p";
        }
        return null;
    }
}
