using System;
using System.Collections.Generic;
using System.Linq;
using RCPsiSquared.Core.F89PathK;
using RCPsiSquared.Diagnostics.Foundation;
using Xunit;
using Xunit.Abstractions;

namespace RCPsiSquared.Diagnostics.Tests.Foundation;

/// <summary>The REAL COUNT-CHANGE CENSUS: locate the real loci on the (1,2) block at odd N where the
/// containment corollary's defective-EP input sits, and classify each one. The instrument is the
/// PT-breaking COUNT CHANGE (<see cref="PathKMonodromyScout.FindRealDefectiveByCountChange"/>): at odd N the
/// reflection sectors are self-conjugate, so a real defective EP is where two real residual strands merge
/// and leave the axis, and the REAL-root count jumps by 2. Counting is immune to the closest-pair masking
/// that hides √-EPs from the gap-field scans at F_53/F_116 density; the validation gates below include the
/// masking victim itself (the N=7 seed q* = 1.5148, absent from today's R-even gap scan).
///
/// <para>PRE-COMMITTED CRITERIA: a count-change point at real q in [0.2, 3] whose AT-aware
/// defective-anywhere reading on the raw (1,2) block is Defective is CLASSIFIED a defective locus;
/// it is a certified seed where an exact certificate also reaches (N=5,7,9, the gcd-layer certificate
/// of experiments/spectral/F89_BETA_EXOTIC_GENERICITY.md). The nine N=11 loci are classified and uncertified;
/// RealDefectiveSeedsTests recomputes that classification at every one of them.
/// Diabolic tangencies (count changes that read semisimple) are reported, not counted. Coverage is the window and the step:
/// two opposite changes inside one step of 0.01 cancel, and at N=11 the pair q = 1.414737, 1.418050 (R-even) does
/// (simulations/f89_near_axis_count.py axis). Run:
/// <c>dotnet test "compute/RCPsiSquared.Diagnostics.Tests" --filter "Category=SEEDCENSUS"
/// --logger "console;verbosity=detailed"</c> (N=11 runs under Category=SLOW_SEEDCENSUS).</para></summary>
public sealed class RealSeedCensusTests
{
    private readonly ITestOutputHelper _out;
    public RealSeedCensusTests(ITestOutputHelper o) => _out = o;

    private const double QLo = 0.2, QHi = 3.0, Step = 0.01;

    private List<PathKMonodromyScout.PtBreakPoint> ScanBoth(int k, out List<PathKMonodromyScout.PtBreakPoint> even,
        out List<PathKMonodromyScout.PtBreakPoint> odd)
    {
        even = PathKMonodromyScout.FindRealDefectiveByCountChange(k, rOdd: false, QLo, QHi, Step);
        odd = PathKMonodromyScout.FindRealDefectiveByCountChange(k, rOdd: true, QLo, QHi, Step);
        return even.Concat(odd).OrderBy(p => p.QStar).ToList();
    }

    private void Print(string label, List<PathKMonodromyScout.PtBreakPoint> pts)
    {
        _out.WriteLine($"{label}: {pts.Count} count-change event(s)");
        foreach (var p in pts)
            _out.WriteLine($"  q*={p.QStar:F6}  realCount {p.RealCountBelow}→{p.RealCountAbove}  " +
                           (p.IsDefective
                               ? $"DEFECTIVE  λ={p.Lambda.Real:F4}{(p.Lambda.Imaginary >= 0 ? "+" : "-")}{Math.Abs(p.Lambda.Imaginary):F4}i  gap={p.MinDefectiveGap:E1}"
                               : "semisimple (tangency/graze)"));
    }

    /// <summary>The census finds the recorded loci (<see cref="RealDefectiveSeeds"/>) and no other, each in its parity:
    /// q* to the record's six decimals beside the census's own 1e-7 bracket, λ to its four.</summary>
    private static void AssertTheRecordedLoci(int n, List<PathKMonodromyScout.PtBreakPoint> even,
        List<PathKMonodromyScout.PtBreakPoint> odd)
    {
        foreach (var (found, parity) in new[] { (even, +1), (odd, -1) })
        {
            var defective = found.Where(p => p.IsDefective).OrderBy(p => p.QStar).ToList();
            var recorded = RealDefectiveSeeds.ForN(n).Where(s => s.RParity == parity).OrderBy(s => s.QStar).ToList();
            Assert.Equal(recorded.Count, defective.Count);
            foreach (var (p, s) in defective.Zip(recorded))
            {
                Assert.True(Math.Abs(p.QStar - s.QStar) <= 5e-7 + 1e-7, $"N={n}: q* = {p.QStar:R}, recorded {s.QStar}");
                Assert.True((p.Lambda - s.LambdaA).Magnitude <= 5e-5 + 1e-6, $"N={n}, q* = {s.QStar}: λ = {p.Lambda}, recorded {s.LambdaA}");
            }
        }
    }

    [Fact]
    [Trait("Category", "SEEDCENSUS")]
    public void N5_Validation_KnownSeeds_Recovered()
    {
        var all = ScanBoth(4, out var even, out var odd);
        Print("N=5 R-even", even);
        Print("N=5 R-odd", odd);

        // The two known R-even real defective loci and the known R-odd one (PROOF_CODIM1 / the census).
        Assert.Contains(even, p => p.IsDefective && Math.Abs(p.QStar - 0.620878) < 2e-3);
        Assert.Contains(even, p => p.IsDefective && Math.Abs(p.QStar - 1.077615) < 2e-3);
        Assert.Contains(odd, p => p.IsDefective && Math.Abs(p.QStar - 2.804888) < 2e-3);
        AssertTheRecordedLoci(5, even, odd);
    }

    [Fact]
    [Trait("Category", "SEEDCENSUS")]
    public void N7_Validation_MaskingVictim_Found()
    {
        var all = ScanBoth(6, out var even, out var odd);
        Print("N=7 R-even", even);
        Print("N=7 R-odd", odd);

        // The known N=7 seed q* = 1.5148 — the locus the R-even gap-field scan MISSES at F_53 density.
        Assert.Contains(all, p => p.IsDefective && Math.Abs(p.QStar - 1.5148) < 3e-3);
        AssertTheRecordedLoci(7, even, odd);
    }

    [Fact]
    [Trait("Category", "SEEDCENSUS")]
    public void N9_TheProbe_SeedExistence()
    {
        var all = ScanBoth(8, out var even, out var odd);
        Print("N=9 R-even", even);
        Print("N=9 R-odd", odd);

        var seeds = all.Where(p => p.IsDefective).ToList();
        _out.WriteLine("");
        _out.WriteLine(seeds.Count > 0
            ? $"VERDICT N=9: {seeds.Count} real defective EP(s) on (1,2) in the window ⟹ the containment " +
              "corollary's per-N seed input EXTENDS to N=9 (the 12-set diamond membership then follows with " +
              "zero new compute, PROOF_CODIM1 §7)."
            : "VERDICT N=9: NO real defective EP found in the window ⟹ the seed input does NOT extend here; " +
              "the corollary stays conditional at N=9 (window-scoped statement).");

        // The documented 0.4755 tangency is a GRAZE: no net count change across the interval, invisible to a grid
        // count by design (see the docstring).
        AssertTheRecordedLoci(9, even, odd);
    }

    [Fact]
    [Trait("Category", "SLOW_SEEDCENSUS")]
    public void N11_TheProbe_ClassifiedLoci()
    {
        var all = ScanBoth(10, out var even, out var odd);
        Print("N=11 R-even", even);
        Print("N=11 R-odd", odd);

        var classified = all.Where(p => p.IsDefective).ToList();
        _out.WriteLine("");
        _out.WriteLine(classified.Count > 0
            ? $"VERDICT N=11: {classified.Count} real loci classified defective on (1,2) in the window; " +
              "classified, not certified (no exact layer certificate reaches N=11)."
            : "VERDICT N=11: no count-change locus with a defective reading found in the window (window-scoped).");
        AssertTheRecordedLoci(11, even, odd);
    }
}
