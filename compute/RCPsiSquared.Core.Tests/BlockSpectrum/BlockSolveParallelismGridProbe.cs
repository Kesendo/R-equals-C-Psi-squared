using System.Diagnostics;
using System.Globalization;
using System.Numerics;
using System.Runtime.InteropServices;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Core.Tests.BlockSpectrum;

/// <summary>The measurement behind <see cref="BlockSolveParallelism"/>. It runs only when PROBE_OUT
/// names the CSV file to append to (skipped otherwise; <c>--filter "Category=PROBE"</c> selects it)
/// and is set by further environment variables: PROBE_N, PROBE_REPEATS; for one block PROBE_SECTORS ("4:3,4:2", joint popcounts) and
/// PROBE_THREADS ("24,8,1"); for the whole spectrum PROBE_PAIRINGS and PROBE_CONFIGS ("6x4,8x3",
/// solves at once × OpenBLAS threads). The runs that set the split are in
/// <c>simulations/results/block_solve_parallelism/</c>. Times are wall and process CPU time; the
/// last column of a grid row is the largest nearest-neighbour distance, sector by sector, to the
/// first run of the same pairing, over n·ε·S (the per-block law of
/// BlockSpectrumEigenvaluesOnlyTests).</summary>
[Collection("OpenBLAS thread count")]
public class BlockSolveParallelismGridProbe
{
    private readonly ITestOutputHelper _out;
    public BlockSolveParallelismGridProbe(ITestOutputHelper output) => _out = output;

    private const double Eps = 2.220446049250313e-16;

    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl, EntryPoint = "openblas_get_parallel")]
    private static extern int openblas_get_parallel();
    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl, EntryPoint = "openblas_get_config")]
    private static extern IntPtr openblas_get_config();
    [DllImport("libopenblas", CallingConvention = CallingConvention.Cdecl, EntryPoint = "openblas_get_num_threads")]
    private static extern int openblas_get_num_threads();

    private static string Env(string k, string d) => Environment.GetEnvironmentVariable(k) ?? d;
    private static int[] Ints(string s) => s.Split(',', StringSplitOptions.RemoveEmptyEntries).Select(int.Parse).ToArray();

    private void Line(string path, string s)
    {
        _out.WriteLine(s);
        File.AppendAllText(path, s + "\n");
    }

    private static (MathNet.Numerics.LinearAlgebra.Matrix<Complex> H, double[] gammas) Model(int N)
    {
        var J = new[] { 0.9, 1.2, 0.7, 1.1, 0.8, 1.3, 1.0, 0.95, 1.15 }.Take(N - 1).ToArray();
        var gammas = new[] { 0.2, 0.05, 0.3, 0.15, 0.25, 0.1, 0.22, 0.12, 0.17, 0.08 }.Take(N).ToArray();
        return (PauliHamiltonian.HeisenbergChain(N, J).ToMatrix(), gammas);
    }

    private static double CpuSeconds()
    {
        var p = Process.GetCurrentProcess();
        p.Refresh();
        return p.TotalProcessorTime.TotalSeconds;
    }

    [SkippableFact]
    [Trait("Category", "PROBE")]
    public void Probe_SingleBlock()
    {
        Skip.If(Environment.GetEnvironmentVariable("PROBE_OUT") is null, "set PROBE_OUT to run the probe");
        int N = int.Parse(Env("PROBE_N", "8"));
        var threads = Ints(Env("PROBE_THREADS", "1,2,4,8,16,24"));
        var sectors = Env("PROBE_SECTORS", "4:3").Split(',').Select(t => t.Split(':').Select(int.Parse).ToArray()).ToArray();
        int repeats = int.Parse(Env("PROBE_REPEATS", "1"));
        string path = Environment.GetEnvironmentVariable("PROBE_OUT")!;
        var (H, gammas) = Model(N);
        var decomp = JointPopcountSectorBuilder.Build(N);
        int original = MklDirect.CurrentThreads() ?? throw new InvalidOperationException("libopenblas is needed.");
        Line(path, $"# parallel={openblas_get_parallel()} config={Marshal.PtrToStringAnsi(openblas_get_config())} cores={Environment.ProcessorCount}");
        Line(path, "kind,N,pc,pr,n,threads,actual,rep,wall_s,cpu_s");
        try
        {
            foreach (var pcpr in sectors)
            {
                var sector = decomp.SectorRanges.First(s => s.PCol == pcpr[0] && s.PRow == pcpr[1]);
                var flat = Enumerable.Range(0, sector.Size).Select(k => decomp.Permutation[sector.Offset + k]).ToArray();
                var block = PerBlockLiouvillianBuilder.BuildBlockZ(H, gammas, flat);
                foreach (int t in threads)
                {
                    MklDirect.ConfigureThreads(t);
                    int actual = openblas_get_num_threads();
                    for (int r = 0; r < repeats; r++)
                    {
                        double c0 = CpuSeconds();
                        var sw = Stopwatch.StartNew();
                        _ = LiouvillianBlockSpectrum.EigenvaluesOnly(block);
                        double wall = sw.Elapsed.TotalSeconds;
                        double cpu = CpuSeconds() - c0;
                        Line(path, string.Create(CultureInfo.InvariantCulture,
                            $"single,{N},{pcpr[0]},{pcpr[1]},{sector.Size},{t},{actual},{r},{wall:F3},{cpu:F3}"));
                    }
                }
            }
        }
        finally
        {
            MklDirect.ConfigureThreads(original);
        }
    }

    /// <summary>Greedy nearest neighbour within each sector's slice (the per-block output is
    /// written sector by sector in a fixed order).</summary>
    private static double MaxNearestPerSector(Complex[] a, Complex[] b, JointPopcountSectorBuilder.Decomposition decomp)
    {
        double worst = 0;
        int off = 0;
        foreach (var s in decomp.SectorRanges)
        {
            var taken = new bool[s.Size];
            for (int i = 0; i < s.Size; i++)
            {
                var x = a[off + i];
                int best = -1; double dist = double.MaxValue;
                for (int j = 0; j < s.Size; j++)
                {
                    if (taken[j]) continue;
                    double dd = (x - b[off + j]).Magnitude;
                    if (dd < dist) { dist = dd; best = j; }
                }
                taken[best] = true;
                worst = Math.Max(worst, dist);
            }
            off += s.Size;
        }
        return worst;
    }

    [SkippableFact]
    [Trait("Category", "PROBE")]
    public void Probe_Grid()
    {
        Skip.If(Environment.GetEnvironmentVariable("PROBE_OUT") is null, "set PROBE_OUT to run the probe");
        int N = int.Parse(Env("PROBE_N", "8"));
        var configs = Env("PROBE_CONFIGS", "6x24").Split(',').Select(c => c.Split('x').Select(int.Parse).ToArray()).ToArray();
        var pairings = Env("PROBE_PAIRINGS", "PiOrbit,PiOrbitChiralCentre").Split(',')
            .Select(Enum.Parse<LiouvillianBlockSpectrum.SectorPairing>).ToArray();
        int repeats = int.Parse(Env("PROBE_REPEATS", "1"));
        string path = Environment.GetEnvironmentVariable("PROBE_OUT")!;
        var (H, gammas) = Model(N);
        int d = 1 << N;
        double S = 2.0 * Math.Sqrt(d) * H.FrobeniusNorm() + 2.0 * d * gammas.Sum();
        var decomp = JointPopcountSectorBuilder.Build(N);
        double law = JointPopcountSectors.MaxSectorSize(N) * Eps * S;
        Line(path, $"# parallel={openblas_get_parallel()} config={Marshal.PtrToStringAnsi(openblas_get_config())} cores={Environment.ProcessorCount}");
        Line(path, "kind,N,pairing,outer,threads,actual,rep,wall_s,cpu_s,dev_over_law");
        try
        {
            foreach (var pairing in pairings)
            {
                Complex[]? reference = null;
                foreach (var cfg in configs)
                {
                    BlockSolveParallelism.OuterOverride = cfg[0];
                    BlockSolveParallelism.ThreadsOverride = cfg[1];
                    for (int r = 0; r < repeats; r++)
                    {
                        int actual = -1;
                        GC.Collect();
                        double c0 = CpuSeconds();
                        var sw = Stopwatch.StartNew();
                        Complex[] spec;
                        using (BlockSolveParallelism.LeaseSolveThreads(cfg[0]))
                        {
                            actual = openblas_get_num_threads();
                            spec = LiouvillianBlockSpectrum.ComputeSpectrumPerBlock(
                                H, gammas, N, LiouvillianBlockSpectrum.EigenPath.Auto, PauliLetter.Z, pairing);
                        }
                        double wall = sw.Elapsed.TotalSeconds;
                        double cpu = CpuSeconds() - c0;
                        reference ??= spec;
                        double dev = MaxNearestPerSector(spec, reference, decomp) / law;
                        Line(path, string.Create(CultureInfo.InvariantCulture,
                            $"grid,{N},{pairing},{cfg[0]},{cfg[1]},{actual},{r},{wall:F3},{cpu:F3},{dev:G3}"));
                    }
                }
            }
        }
        finally
        {
            BlockSolveParallelism.OuterOverride = null;
            BlockSolveParallelism.ThreadsOverride = null;
        }
    }
}
