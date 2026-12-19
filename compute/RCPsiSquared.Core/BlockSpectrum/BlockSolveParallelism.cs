using RCPsiSquared.Core.Numerics;

namespace RCPsiSquared.Core.BlockSpectrum;

/// <summary>How the block path shares the cores: <see cref="Outer"/> sector eigensolves at once,
/// with the OpenBLAS thread count set to ProcessorCount / outer while a
/// <see cref="LeaseSolveThreads"/> lease is held. The lease reaches the solves where MklDirect's
/// zgeev chain resolves to OpenBLAS, as it does on the dev machine (MathNet's MKL library does
/// not export zgeev_); where mkl_rt resolves first, and under
/// <see cref="LiouvillianBlockSpectrum.EigenPath.MathNet"/> (MKL's Evd), it does not touch them.
///
/// <para>Chosen from a grid on one machine at N = 8 on 2026-12-19, as the compromise across the
/// two sector pairings; the runs are in <c>simulations/results/block_solve_parallelism/</c>,
/// measured with <c>BlockSolveParallelismGridProbe</c> in the Core tests. The machine has 24 cores,
/// 8 performance and 16 efficiency. One eigenvalues-only zgeev of the 3920-row block of N = 8 took
/// 33 s on one thread, 16.5 s on four, 15.7 s on eight and 22 s on 24, the last at 246 s of CPU
/// time, and the 7056-row block of N = 9 took 85 s on four, 78 s on eight and 95 s on 24 (one run
/// each). The whole N = 8 spectrum of a Heisenberg chain, through
/// <c>LiouvillianBlockSpectrum.ComputeSpectrumPerBlock</c>: six solves at once on four threads took
/// 27 s with the Π-fixed centre through its chiral split and 38 s under the plain Π-orbit pairing
/// (medians of three runs, spread under half a second; CPU time over wall time about 3.7 and 6.5),
/// against 48 to 55 s and 72 to 91 s with the count at MklDirect's lazy default of 24, at 695 to
/// 1666 s of CPU time (five runs per pairing). Eight solves on three threads, and eight or twelve on
/// two, won the chiral centre and lost the Π-orbit pairing (23 s and 43 s; 25 s and 49 s); four on
/// four lost the chiral centre and was marginally faster under the Π-orbit pairing (30 s; 38.1
/// against 38.4 s); the other splits tried lost both. Not measured: other machines, other models,
/// N ≠ 8 for the whole spectrum, and the other entry points that take a lease. A single solve at
/// outer = 1 gets 24 threads, slower for a lone block than every count from two to sixteen that was
/// measured, and under <see cref="LiouvillianBlockSpectrum.EigenPath.Auto"/> the native blocks of
/// N ≥ 9 run on ProcessorCount / Outer threads too, which was not timed; the N = 9 chain run of
/// docs/proofs/PROOF_F1_GENERAL_TOPOLOGY.md predates this split.</para></summary>
public static class BlockSolveParallelism
{
    private static readonly object Gate = new();
    private static int _holders;
    private static int? _saved;
    private static long _leasesTaken;

    /// <summary>Set only by the grid probe that measures this setting; null in normal use.</summary>
    internal static int? OuterOverride { get; set; }

    /// <summary>Set only by the grid probe: the thread count a lease sets in place of
    /// ProcessorCount / outer; null in normal use.</summary>
    internal static int? ThreadsOverride { get; set; }

    /// <summary>How many leases were taken in this process, so a test can see that a path took
    /// one.</summary>
    internal static long LeasesTaken => Interlocked.Read(ref _leasesTaken);

    /// <summary>The number of sector eigensolves the block path runs at once.</summary>
    public static int Outer => OuterOverride ?? Math.Max(1, Environment.ProcessorCount / 4);

    /// <summary>While the returned lease is held, OpenBLAS runs on ProcessorCount /
    /// <paramref name="outer"/> threads, at least one, or, when it overlaps an earlier lease, on
    /// that lease's count: the first lease saves the library's count and sets its own, which holds
    /// until the last is released and the saved count is restored. The count is one number for the
    /// whole process, and OpenBLAS offers no count per calling thread in this build (its
    /// openblas_set_num_threads_local, OpenBLAS PR #4425, sets the global count outside OpenMP), so
    /// a LAPACK call elsewhere in the process during a lease runs on the leased count as well, which
    /// changes its speed and can change its rounding (a thread count is a summation order). Without
    /// libopenblas the lease does nothing.</summary>
    public static IDisposable LeaseSolveThreads(int outer)
    {
        if (outer < 1) throw new ArgumentOutOfRangeException(nameof(outer), outer, "outer must be at least 1.");
        int threads = ThreadsOverride ?? Math.Max(1, Environment.ProcessorCount / outer);
        Interlocked.Increment(ref _leasesTaken);
        lock (Gate)
        {
            if (_holders == 0)
            {
                _saved = MklDirect.CurrentThreads();
                if (_saved is not null) MklDirect.ConfigureThreads(threads);
            }
            _holders++;
        }
        return new Lease();
    }

    private sealed class Lease : IDisposable
    {
        private int _released;

        public void Dispose()
        {
            if (Interlocked.Exchange(ref _released, 1) == 1) return;
            lock (Gate)
            {
                _holders--;
                if (_holders == 0 && _saved is int saved) MklDirect.ConfigureThreads(saved);
            }
        }
    }
}
