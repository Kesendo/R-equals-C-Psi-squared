using System;
using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Core.Quadrupolar;

/// <summary>The spectral densities J₀, J₁, J₂ in the normalization of the claims: the dissipator is
/// Σ_m J_|m|·D[T₂ₘ] with each pair's two jumps at one rate (rates of their own below), so at spin 3/2 R₁ = 6J₁ and 6J₂ and R₂f = 3(J₀ + J₁). The papers read on the data
/// pages write R₂f = J₀ + J₁; <see cref="FromLiterature"/> divides by 3. Signs are not checked: the
/// witnesses' controls use negative densities.
///
/// <para>Unequal up and down rates (<c>experiments/nmr/THE_SODIUM_CHAIN_UNEQUAL_RATES.md</c>, "Unequal up and down rates"): with
/// <see cref="J1Lowering"/> or <see cref="J2Lowering"/> set, J₁ and J₂ are the rates of the raising jumps T₂,₊₁ and
/// T₂,₊₂ and the two set values those of the lowering jumps T₂,₋₁ and T₂,₋₂; unset, a pair runs at one rate.</para></summary>
public sealed record QuadrupolarRates(BigRational J0, BigRational J1, BigRational J2)
{
    public static QuadrupolarRates FromLiterature(BigRational j0, BigRational j1, BigRational j2) =>
        new(j0 / 3, j1 / 3, j2 / 3);

    /// <summary>The rate of T₂,₋₁ where it differs from that of T₂,₊₁.</summary>
    public BigRational? J1Lowering { get; init; }

    /// <summary>The rate of T₂,₋₂ where it differs from that of T₂,₊₂.</summary>
    public BigRational? J2Lowering { get; init; }

    /// <summary>Whether a pair's raising and lowering jump run at different rates.</summary>
    public bool HasUnequalPair => ByOrder(1) != ByOrder(-1) || ByOrder(2) != ByOrder(-2);

    /// <summary>The rate of the jump T₂,q.</summary>
    public BigRational ByOrder(int q) => q switch
    {
        0 => J0,
        1 => J1,
        -1 => J1Lowering ?? J1,
        2 => J2,
        -2 => J2Lowering ?? J2,
        _ => throw new ArgumentOutOfRangeException(nameof(q)),
    };
}
