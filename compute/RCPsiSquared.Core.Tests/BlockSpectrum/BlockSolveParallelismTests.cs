using System.Linq;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using Xunit;

namespace RCPsiSquared.Core.Tests.BlockSpectrum;

/// <summary>The OpenBLAS thread count is one number for the whole process, so these tests run
/// alone, after the parallel ones. Exact comparisons of two runs outside this collection
/// (F108DispatchTests, LiouvillianSectorSweepTests) hold because every lease in the parallel phase
/// asks for the same count, ProcessorCount / Outer: a test that takes a lease with another outer,
/// forces EigenPath.MklDirectNative or calls MklDirect.ConfigureThreads belongs in here.</summary>
[CollectionDefinition("OpenBLAS thread count", DisableParallelization = true)]
public class OpenBlasThreadCountCollection { }

/// <summary>The lease that shares the cores among the block path's solves
/// (<see cref="BlockSolveParallelism"/>): it sets ProcessorCount / outer threads, overlapping
/// leases keep the first one's count, and the last release restores the count it found.</summary>
[Collection("OpenBLAS thread count")]
public class BlockSolveParallelismTests
{
    /// <summary>The count before the leases is set to 3, a value no lease below sets
    /// (ProcessorCount / ProcessorCount = 1, ProcessorCount / 1), so a restore that does nothing
    /// fails here. The check needs more than three cores and fails, rather than passing empty, on
    /// a smaller machine.</summary>
    [Fact]
    public void Lease_SetsTheSharedCount_OverlapsKeepTheFirst_LastReleaseRestores()
    {
        int? original = MklDirect.CurrentThreads();
        Assert.NotNull(original);
        int cores = Environment.ProcessorCount;
        Assert.True(cores > 3, $"the check needs more than three cores; this machine has {cores}.");
        IDisposable? first = null, second = null;
        try
        {
            MklDirect.ConfigureThreads(3);
            first = BlockSolveParallelism.LeaseSolveThreads(cores);
            Assert.Equal(1, MklDirect.CurrentThreads());
            second = BlockSolveParallelism.LeaseSolveThreads(1);
            Assert.Equal(1, MklDirect.CurrentThreads());
            first.Dispose();
            Assert.Equal(1, MklDirect.CurrentThreads());
            first.Dispose();
            Assert.Equal(1, MklDirect.CurrentThreads());
            second.Dispose();
            Assert.Equal(3, MklDirect.CurrentThreads());
            Assert.Throws<ArgumentOutOfRangeException>(() => BlockSolveParallelism.LeaseSolveThreads(0));
            Assert.Equal(3, MklDirect.CurrentThreads());
        }
        finally
        {
            // A failed assert must not leave a lease held: every later lease would do nothing.
            first?.Dispose();
            second?.Dispose();
            MklDirect.ConfigureThreads(original!.Value);
        }
    }

    /// <summary>The four Core entry points with a parallel solve loop take a lease and give the
    /// count back. The count set before them differs from the one their lease sets, so a lease
    /// that restores nothing fails; the Cli's copy of the loop is not covered here.</summary>
    [Fact]
    public void EveryParallelBlockPath_TakesALease_AndRestoresTheCount()
    {
        int? original = MklDirect.CurrentThreads();
        Assert.NotNull(original);
        const int N = 4;
        // Mirrored couplings and rates, so the F71 refinement holds for this input.
        var gammas = new[] { 0.2, 0.05, 0.05, 0.2 };
        var H = PauliHamiltonian.HeisenbergChain(N, new[] { 0.9, 1.2, 0.9 }).ToMatrix();
        var paths = new (string Name, Action Run)[]
        {
            ("ComputeSpectrum", () => LiouvillianBlockSpectrum.ComputeSpectrum(PauliDephasingDissipator.BuildZ(H, gammas), N)),
            ("ComputeSpectrumPerBlock", () => LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(H, gammas, N)),
            ("F71 ComputeSpectrumPerBlock", () => F71MirrorBlockRefinement.ComputeSpectrumPerBlock(H, gammas, N)),
            ("sector sweep, capped", () => LiouvillianSectorSweep.Build(N, gammas, sectorDimCap: 20)),
        };
        int leased = Math.Max(1, Environment.ProcessorCount / BlockSolveParallelism.Outer);
        int preset = leased == 3 ? 2 : 3;
        try
        {
            MklDirect.ConfigureThreads(preset);
            foreach (var (name, run) in paths)
            {
                long before = BlockSolveParallelism.LeasesTaken;
                run();
                Assert.True(BlockSolveParallelism.LeasesTaken > before, $"{name} took no lease.");
                Assert.True(MklDirect.CurrentThreads() == preset, $"{name} left the count at {MklDirect.CurrentThreads()}.");
            }
        }
        finally
        {
            MklDirect.ConfigureThreads(original!.Value);
        }
    }
}
