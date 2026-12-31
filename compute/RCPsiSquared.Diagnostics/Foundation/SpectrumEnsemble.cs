using System;
using System.Collections.Generic;
using System.Numerics;
using System.Threading.Tasks;
using RCPsiSquared.Core.BlockSpectrum;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>Many independent spectra solved side by side, the cores shared out by
/// <see cref="BlockSolveParallelism.LeaseSolveThreads"/>: one thread each when there are as many spectra as cores,
/// at most as many as a sector solve of the block path gets when there are few. Anything random is drawn before the
/// call, in order, or inside it from a seed of its own index, so the readings are those of a loop.</summary>
internal static class SpectrumEnsemble
{
    /// <summary>solve(0), …, solve(count − 1), in that order.</summary>
    public static IReadOnlyList<Complex>[] Solve(int count, Func<int, IReadOnlyList<Complex>> solve)
    {
        int atOnce = Math.Clamp(count, BlockSolveParallelism.Outer, Environment.ProcessorCount);
        var results = new IReadOnlyList<Complex>[count];
        using var threads = BlockSolveParallelism.LeaseSolveThreads(atOnce);
        Parallel.For(0, count, new ParallelOptions { MaxDegreeOfParallelism = atOnce }, i => results[i] = solve(i));
        return results;
    }
}
