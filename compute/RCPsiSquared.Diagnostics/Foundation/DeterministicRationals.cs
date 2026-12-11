using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>A deterministic draw of small rationals for the gates of the sodium chain's children (a linear congruential
/// sequence), so that a gate's points are fixed by its seed and the same on every run and machine.</summary>
internal sealed class DeterministicRationals
{
    private ulong _state;

    public DeterministicRationals(ulong seed) => _state = seed;

    /// <summary>An integer in [lo, hiExclusive).</summary>
    public long Next(long lo, long hiExclusive)
    {
        _state = unchecked(_state * 6364136223846793005UL + 1442695040888963407UL);
        return lo + (long)((_state >> 33) % (ulong)(hiExclusive - lo));
    }

    /// <summary>An integer in [lo, hiExclusive) over <paramref name="den"/>.</summary>
    public BigRational Fraction(long lo, long hiExclusive, long den) => new(Next(lo, hiExclusive), den);

    /// <summary>A non-zero integer of magnitude at most <paramref name="maxMagnitude"/>, of either sign, over <paramref name="den"/>.</summary>
    public BigRational NonZero(long maxMagnitude, long den)
    {
        long v = Next(1, maxMagnitude + 1);
        return new BigRational(Next(0, 2) == 0 ? v : -v, den);
    }
}
