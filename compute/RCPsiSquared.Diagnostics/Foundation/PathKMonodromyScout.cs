using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using System.Threading.Tasks;
using MathNet.Numerics.LinearAlgebra;
using MathNet.Numerics.LinearAlgebra.Factorization;
using RCPsiSquared.Core.BlockSpectrum;
using RCPsiSquared.Core.F89PathK;
using RCPsiSquared.Core.Numerics;
using static RCPsiSquared.Core.BlockSpectrum.LiouvillianBlockSpectrum;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>Generalises the path-3 octic monodromy (Gal(F_8)=S_8, --root galoismonodromy) off path-3 to
/// arbitrary path-k. The (SE,DE) S₂-symmetric block 2M(q)=A+q·C is built for any nBlock=k+1 via
/// <see cref="F89PathKSeDeBlock"/>; the AT-locked half is identified exactly by matching the block spectrum
/// at the base q0 against the roots of the reconstructed AT factor (<see cref="F89AtFactorReconstruction"/>,
/// the rate-confined invariant subspace, since the naive Slater rule fails from path-5); the remaining
/// residual strands (degree F_d = 8/18/32/53 for k=3/4/5/6) carry the H_B-mixed Galois group. As q loops the
/// complex plane the residual strands braid; lassoing every branch point (EP) from a common base and
/// union-finding the transposition graph reconstructs the monodromy = Galois group from below (S_d ⟺ the
/// residual graph is connected). A SCOUT: it validates against the known Gal = S_8 (path-3) / S_18 (path-4)
/// algebraic certificates, and maps the entirely-uncomputed path-4+ branch geometry (EP count, locations,
/// any diabolic point). The within-block σ_T fold (zeros/twins) is deliberately NOT carried over: it is
/// N=4-only (foldcross), so the cross-block "± is the road" layer is a separate, later step.
///
/// <para>Reuses the generic <see cref="Monodromy"/> tracker; the path-3 witness <see cref="GaloisMonodromyWitness"/>
/// stays the validated N=4 special case.</para></summary>
public static class PathKMonodromyScout
{
    /// <summary>For the scans, which solve their points side by side.</summary>
    private static IDisposable OneThreadEach() => BlockSolveParallelism.LeaseSolveThreads(Environment.ProcessorCount);

    private static Complex[,] ToComplex(RCPsiSquared.Core.Numerics.GaussianInteger[,] g)
    {
        int d = g.GetLength(0);
        var c = new Complex[d, d];
        for (int r = 0; r < d; r++)
            for (int s = 0; s < d; s++)
                c[r, s] = new Complex((double)g[r, s].Re, (double)g[r, s].Im);
        return c;
    }

    // 2M(q) = A + q·C, extracted once at q0=0 (=A) and q0=1 (C = 2M(1)−A). Eigenvalues of (A+qC)/2 are λ_k.
    public static (Complex[,] A, Complex[,] C) BuildLinear(int nBlock)
    {
        var a = ToComplex(F89PathKSeDeBlock.BuildTwoTimesSymBlock(q0: 0, nBlock: nBlock));
        var m1 = ToComplex(F89PathKSeDeBlock.BuildTwoTimesSymBlock(q0: 1, nBlock: nBlock));
        int d = a.GetLength(0);
        var c = new Complex[d, d];
        for (int r = 0; r < d; r++)
            for (int s = 0; s < d; s++)
                c[r, s] = m1[r, s] - a[r, s];
        return (a, c);
    }

    // all block roots λ_k at complex q.
    public static Complex[] AllRootsAt(Complex[,] a, Complex[,] c, Complex q)
    {
        int d = a.GetLength(0);
        var m = Matrix<Complex>.Build.Dense(d, d, (r, s) => a[r, s] + q * c[r, s]);
        return EigenvaluesOnly(m).Select(v => v / 2).ToArray();
    }

    // the AT-locked eigenvalues λ_AT at integer q0, from the exact reconstructed AT factor (roots 2·λ_AT).
    private static Complex[] AtRootsAt(int k, int q0)
    {
        var coeffs = F89AtFactorReconstruction.ForPathK(k);             // monic, lowest-first, ×2 scale
        // the AT factor is built at q0=2 inside ForPathK; rescale roots by the linear-in-q structure is not
        // needed — we evaluate identification at the SAME q0=2 base the factor is built for.
        int d = coeffs.Length - 1;
        var comp = Matrix<Complex>.Build.Dense(d, d);                   // companion matrix of the monic poly
        for (int i = 0; i < d; i++)
            comp[i, d - 1] = -new Complex((double)coeffs[i].Re, (double)coeffs[i].Im);
        for (int i = 1; i < d; i++) comp[i, i - 1] = Complex.One;
        return EigenvaluesOnly(comp).Select(v => v / 2).ToArray();    // 2·λ_AT → λ_AT
    }

    /// <summary>The residual (H_B-mixed, non-AT) start-indices among the block roots at q0, identified by
    /// removing the strands nearest the exact AT eigenvalues. Returns (residualIndices, atIndices).</summary>
    public static (int[] residual, int[] at) ResidualIndices(int k, Complex[] r0)
    {
        var atRoots = AtRootsAt(k, 2);
        var atIdx = new HashSet<int>();
        foreach (var t in atRoots)
        {
            int best = -1; double bd = double.PositiveInfinity;
            for (int i = 0; i < r0.Length; i++)
                if (!atIdx.Contains(i)) { double dd = (r0[i] - t).Magnitude; if (dd < bd) { bd = dd; best = i; } }
            atIdx.Add(best);
        }
        var residual = Enumerable.Range(0, r0.Length).Where(i => !atIdx.Contains(i)).ToArray();
        return (residual, atIdx.OrderBy(x => x).ToArray());
    }

    /// <summary>The F_d residual roots λ_k(q) at q for path-k: <see cref="AllRootsAt"/> with the AT-locked
    /// strands removed. The path-k analogue of <see cref="GaloisMonodromyWitness.OcticRootsAt"/>; reproduces
    /// the path-3 octic exactly at q=2 (the trusted cross-check).
    /// <para><b>SCOPE (R-7): valid ONLY at q≈2.</b> <see cref="ResidualIndices"/> matches against
    /// <c>AtRootsAt(k, 2)</c> — the AT factor reconstructed at a FIXED q0=2 (the naive Slater rule that would
    /// give analytic q-scaling fails from path-5). The block's true AT eigenvalues move with q (Im ∝ J=qγ),
    /// so away from q=2 the nearest-match mis-labels which strands are AT. Use this for the single-q
    /// cross-check only; the diabolic gap-scan tracks the residual SET from q=2 by continuity instead (the
    /// residual set is monodromy-invariant: F_AT·F_residual are distinct factors). See FindDiabolics.</para></summary>
    public static Complex[] ResidualRootsAt(int k, Complex q)
    {
        var (a, c) = BuildLinear(k + 1);                 // nBlock = k+1
        var all = AllRootsAt(a, c, q);
        var (residual, _) = ResidualIndices(k, all);     // tuple (residual, at); AT-locked stripped via ForPathK
        return residual.Select(i => all[i]).ToArray();
    }

    /// <summary>The residual (H_B-mixed) roots at an ARBITRARY q, tracked by nearest-neighbour continuity
    /// from the base q0=2 (where the residual SET is identified exactly by <see cref="ResidualIndices"/>).
    /// The q-general companion to <see cref="ResidualRootsAt"/> (which is q≈2-only, R-7): the residual SET is
    /// monodromy-invariant (F_AT·F_residual are distinct factors, the AT strands single-valued), so SET
    /// membership survives any label permutations on the path. AT-free by construction — the AT-locked strands
    /// are not returned, so the same-⟨n_XY⟩ AT exact degeneracies that flood the full-block gap field at N≥6
    /// never enter this root set. <paramref name="steps"/> discretises the q0→q segment.</summary>
    public static Complex[] ResidualRootsTracked(int k, Complex q, int steps = 160)
    {
        var (a, c) = BuildLinear(k + 1);
        var (residual, _) = ResidualIndices(k, AllRootsAt(a, c, new Complex(2, 0)));
        return ResidualRootsTrackedCore(a, c, residual, q, steps);
    }

    // Track the full block from q0=2 to q by nearest-neighbour continuity, then keep only the strands whose
    // START-LABEL (index at q0) is in the residual SET. traj[step][startLabel] = that strand's position.
    private static Complex[] ResidualRootsTrackedCore(Complex[,] a, Complex[,] c, int[] residualStart, Complex q, int steps)
    {
        var q0 = new Complex(2, 0);
        if ((q - q0).Magnitude < 1e-12)                          // at the base, tracking is the identity
        {
            var r0 = AllRootsAt(a, c, q0);
            return residualStart.Select(i => r0[i]).ToArray();
        }
        var path = new Complex[steps + 1];
        for (int s = 0; s <= steps; s++) path[s] = q0 + (q - q0) * ((double)s / steps);
        var traj = Monodromy.TrajectoryAlongPath(qq => AllRootsAt(a, c, qq), path);
        var last = traj[steps];                                  // last[startLabel] = position at q
        return residualStart.Select(i => last[i]).ToArray();
    }

    /// <summary>Gradient-free descent on the RESIDUAL min-gap field toward a coalescence q*, by LOCAL
    /// continuity (no per-probe re-tracking from q0). The residual roots at the seed are tracked from q0=2
    /// once; each probe then computes the full roots (one EVD) and reads the residual subset by local
    /// nearest-neighbour continuity from the current point. The fast replacement for GapRefine on a residual
    /// roots closure (which re-tracks O(trackSteps) per probe — the bottleneck of the broad N≥7 scan).</summary>
    public static Complex GapRefineResidualLocalAt(int k, Complex seed, double cell, int trackSteps = 160)
    {
        var (a, c) = BuildLinear(k + 1);
        var (residual, _) = ResidualIndices(k, AllRootsAt(a, c, new Complex(2, 0)));
        return GapRefineResidualLocal(a, c, residual, seed, cell, trackSteps);
    }

    private static Complex GapRefineResidualLocal(Complex[,] a, Complex[,] c, int[] residual, Complex seed, double cell, int trackSteps)
    {
        // residual roots at qTo, by local nearest-neighbour continuity from `from` (the residual roots at
        // qFrom), sub-stepped so no hop exceeds ~0.01 — keeps an AT strand from being mis-adopted where a
        // residual strand's Re passes near an AT rung (-2/-4/-6).
        Complex[] Local(Complex[] from, Complex qFrom, Complex qTo)
        {
            int sub = Math.Max(1, (int)Math.Ceiling((qTo - qFrom).Magnitude / 0.01));
            var pos = from;
            for (int s = 1; s <= sub; s++)
            {
                var full = AllRootsAt(a, c, qFrom + (qTo - qFrom) * ((double)s / sub));
                var used = new bool[full.Length];
                var next = new Complex[pos.Length];
                for (int i = 0; i < pos.Length; i++)
                {
                    int best = -1; double bd = double.PositiveInfinity;
                    for (int j = 0; j < full.Length; j++)
                        if (!used[j]) { double d = (full[j] - pos[i]).Magnitude; if (d < bd) { bd = d; best = j; } }
                    used[best] = true; next[i] = full[best];
                }
                pos = next;
            }
            return pos;
        }

        var cur = ResidualRootsTrackedCore(a, c, residual, seed, trackSteps);   // residual roots at seed (global track once)
        Complex center = seed;
        double half = cell / 2, curGap = MinGap(cur);
        for (int it = 0; it < 40 && half > 1e-8; it++)
        {
            Complex best = center; double bestGap = curGap; Complex[] bestRoots = cur; bool moved = false;
            foreach (var off in new[]
            {
                new Complex(half, 0), new Complex(-half, 0), new Complex(0, half), new Complex(0, -half),
                new Complex(half, half), new Complex(half, -half), new Complex(-half, half), new Complex(-half, -half),
            })
            {
                var probe = Local(cur, center, center + off);
                double g = MinGap(probe);
                if (g < bestGap) { bestGap = g; best = center + off; bestRoots = probe; moved = true; }
            }
            if (moved) { center = best; curGap = bestGap; cur = bestRoots; } else half /= 2;
        }
        return center;
    }

    /// <summary>Whether the small monodromy loop of the RESIDUAL strands about <paramref name="q"/> is the
    /// identity (no braid ⟹ diabolic candidate) vs a transposition (a √-branch ⟹ defective EP). The fast,
    /// AT-clean replacement for a full-block loop at N≥6: a full-block loop is contaminated by the dense AT
    /// near-degeneracies (false transpositions), and a residual-roots loop that re-tracks from q0 at every loop
    /// point is nested O(loopSteps × trackSteps). See <see cref="ResidualLoopIsIdentity"/>.</summary>
    public static bool ResidualLoopIsIdentityAt(int k, Complex q, double radius = 0.004, int steps = 240, int trackSteps = 160)
    {
        var (a, c) = BuildLinear(k + 1);
        var (residual, _) = ResidualIndices(k, AllRootsAt(a, c, new Complex(2, 0)));
        return ResidualLoopIsIdentity(a, c, residual, q, radius, steps, trackSteps);
    }

    // Walk the circle center + radius·e^{iθ} (θ: 0→2π), following ONLY the residual strands by local
    // nearest-neighbour continuity over the FULL roots at each loop point. The residual positions at the loop
    // start (θ=0) are obtained ONCE by global tracking from q0=2; thereafter each step is a single EVD, so the
    // cost is trackSteps + steps (not steps × trackSteps). AT strands are present in the full roots but never
    // adopted (a residual strand's continuation is its own nearest root, never a far AT strand), so AT
    // near-degeneracies cannot contaminate the count. Identity ⟺ every residual strand returns to its own
    // start position; a strand landing on another's start is a braid (a √-branch defective EP).
    private static bool ResidualLoopIsIdentity(Complex[,] a, Complex[,] c, int[] residual, Complex center,
        double radius, int steps, int trackSteps)
    {
        Complex Pt(int s) => center + radius * new Complex(Math.Cos(2 * Math.PI * s / steps), Math.Sin(2 * Math.PI * s / steps));
        var start = ResidualRootsTrackedCore(a, c, residual, Pt(0), trackSteps);  // residual positions at θ=0
        int rd = start.Length;
        var cur = (Complex[])start.Clone();
        for (int s = 1; s <= steps; s++)
        {
            var full = AllRootsAt(a, c, Pt(s));
            var used = new bool[full.Length];
            var next = new Complex[rd];
            for (int i = 0; i < rd; i++)                          // each residual strand -> its nearest unused full root
            {
                int best = -1; double bd = double.PositiveInfinity;
                for (int j = 0; j < full.Length; j++)
                    if (!used[j]) { double d = (full[j] - cur[i]).Magnitude; if (d < bd) { bd = d; best = j; } }
                used[best] = true; next[i] = full[best];
            }
            cur = next;
        }
        for (int i = 0; i < rd; i++)                              // identity iff strand i returned to start i
        {
            int best = -1; double bd = double.PositiveInfinity;
            for (int j = 0; j < rd; j++) { double d = (cur[i] - start[j]).Magnitude; if (d < bd) { bd = d; best = j; } }
            if (best != i) return false;
        }
        return true;
    }

    /// <summary>The σ_T classification of the residual strands under the GLOBAL palindrome fold
    /// λ ↦ −λ̄ − 2σ (σ = nBlock = −N centre). For each residual strand i, FoldPartner[i] = j if its
    /// fold-image is residual strand j (within-block): i==j ⟹ an on-fold "zero" (self-mirror, Re λ ≈ −σ),
    /// i≠j ⟹ a within-block "twin" (a ± mode). FoldPartner[i] = −1 ⟹ CROSS-block: the fold-image is not in
    /// the (SE,DE) residual at all, so the strand's mirror partner lives in the (SE,w_{N−2}) block (foldcross).
    /// At path-3 (partner=self, N=4) this reproduces the within-block σ_T: 4 zeros + 2 twin-pairs. At path-k≥4
    /// every strand is cross-block (0 zeros), since the (SE,DE) block no longer self-folds.</summary>
    public static int[] FoldPartners(Complex[] residualRoots, int nBlock, double tol = 1e-4)
    {
        double sigma = nBlock;
        var part = new int[residualRoots.Length];
        for (int i = 0; i < residualRoots.Length; i++)
        {
            var img = new Complex(-residualRoots[i].Real - 2 * sigma, residualRoots[i].Imaginary);
            int best = -1; double bd = double.PositiveInfinity;
            for (int j = 0; j < residualRoots.Length; j++)
            {
                double d = (residualRoots[j] - img).Magnitude;
                if (d < bd) { bd = d; best = j; }
            }
            part[i] = bd < tol ? best : -1;            // −1 = cross-block (fold-image outside the residual)
        }
        return part;
    }

    private static int Moved(int[] perm) => Enumerable.Range(0, perm.Length).Count(i => perm[i] != i);

    // the cycles (length ≥ 2) of perm restricted to the residual strands, as lists of residual positions
    // (0..rd−1). Called only when every moved index is residual, so each cycle stays within the residual set.
    private static List<int[]> ResidualCycles(int[] perm, Dictionary<int, int> pos)
    {
        var cycles = new List<int[]>();
        var seen = new HashSet<int>();
        foreach (var idx in pos.Keys)
        {
            if (seen.Contains(idx) || perm[idx] == idx) continue;
            var cyc = new List<int>();
            int cur = idx;
            while (!seen.Contains(cur)) { seen.Add(cur); cyc.Add(pos[cur]); cur = perm[cur]; }
            if (cyc.Count >= 2) cycles.Add(cyc.ToArray());
        }
        return cycles;
    }

    // detour lasso bridging over the q=0 super-branch (the q^(big) factor), as in the path-3 witness.
    private static Complex[] DetourLasso(Complex q0, Complex ep, double radius)
    {
        double sgn = ep.Imaginary >= 0 ? 1.0 : -1.0;
        double h = 1.8 * sgn;
        Complex up0 = new(q0.Real, h), upE = new(ep.Real, h);
        Complex enter = ep + new Complex(0, radius * sgn);
        var pts = new List<Complex> { q0 };
        void Line(Complex a, Complex b)
        {
            int n = Math.Max(40, (int)(120 * (b - a).Magnitude));
            for (int kk = 1; kk <= n; kk++) pts.Add(a + (b - a) * ((double)kk / n));
        }
        Line(q0, up0); Line(up0, upE); Line(upE, enter);
        double th0 = Math.Atan2(enter.Imaginary - ep.Imaginary, enter.Real - ep.Real);
        const int nC = 240;
        for (int kk = 1; kk <= nC; kk++) { double th = th0 + 2 * Math.PI * kk / nC; pts.Add(ep + radius * new Complex(Math.Cos(th), Math.Sin(th))); }
        Line(enter, upE); Line(upE, up0); Line(up0, q0);
        return pts.ToArray();
    }

    // find branch points by the topological monodromy-cell test (an EP makes a small enclosing loop braid).
    public static List<Complex> FindBranchPoints(Func<Complex, Complex[]> roots,
        double reLo, double reHi, double imLo, double imHi, double cell, double mask = 0.20)
    {
        int nRe = Math.Max(1, (int)((reHi - reLo) / cell)), nIm = Math.Max(1, (int)((imHi - imLo) / cell));
        var fires = new bool[nRe, nIm];
        using (OneThreadEach())
        Parallel.For(0, nRe, ir =>
        {
            double re = reLo + ir * cell + cell / 2;
            for (int ii = 0; ii < nIm; ii++)
            {
                var c = new Complex(re, imLo + ii * cell + cell / 2);
                if (c.Magnitude >= mask && Moved(Monodromy.Permutation(roots, c, cell * 0.62, 80)) > 0)
                    fires[ir, ii] = true;
            }
        });

        var found = new List<Complex>();
        for (int ir = 0; ir < nRe; ir++)
            for (int ii = 0; ii < nIm; ii++)
            {
                if (!fires[ir, ii]) continue;
                var c0 = new Complex(reLo + ir * cell + cell / 2, imLo + ii * cell + cell / 2);
                if (found.Any(b => (b - c0).Magnitude < 1.5 * cell)) continue;
                var c = QuarterRefine(roots, c0, cell);
                if (found.Any(b => (b - c).Magnitude < 0.02)) continue;
                if (Moved(Monodromy.Permutation(roots, c, 0.6 * cell, 200)) > 0) found.Add(c);
            }
        return found;
    }

    private static Complex QuarterRefine(Func<Complex, Complex[]> roots, Complex c, double cell)
    {
        double half = cell / 2;
        for (int it = 0; it < 9 && half > 3e-4; it++)
        {
            double q = half / 2;
            Complex pick = c; bool found = false;
            foreach (var off in new[] { new Complex(q, q), new Complex(-q, q), new Complex(q, -q), new Complex(-q, -q) })
                if (Moved(Monodromy.Permutation(roots, c + off, half * 0.95, 100)) > 0) { pick = c + off; found = true; break; }
            c = pick; half = q;
            if (!found) { /* EP near centre, keep shrinking */ }
        }
        return c;
    }

    // ---- the diabolic hunt (the N=4→N=5 forward edge): gap-minima that DON'T braid (identity loop) ----

    /// <summary>A coalescence found by <see cref="FindDiabolics"/>. QValue = q* where two strands meet,
    /// MergeLambda = their midpoint λ_d; IsSemisimple = EpCharacter reads Diabolic (geo=alg, departure≈0,
    /// NOT a Jordan block); LoopIsIdentity = a small q-loop about q* braids nothing (necessary-not-sufficient
    /// for diabolic, R-3); Gap = refined min gap; GapScalingExponent = the gap's power-law in |q−q*|
    /// (≈1 is an analytic-split candidate; ≈½ corroborates a square-root branch).
    /// Analytic-defective collisions can split linearly: full-sector geometric multiplicity decides character.
    /// PairIsResidual = both
    /// coalescing strands are H_B-mixed residual (not AT-locked), tested by continuity from q=2.</summary>
    public sealed record DiabolicPoint(
        Complex QValue, Complex MergeLambda, bool IsSemisimple, bool LoopIsIdentity,
        double Gap, double GapScalingExponent, bool PairIsResidual);

    /// <summary>The minimum pairwise gap among a set of roots (the coalescence indicator). Public so the
    /// XXZ Δ-test (<c>XxzCoherenceBlock</c>) reuses the same locator (R-1).</summary>
    public static double MinGap(Complex[] r)
    {
        double m = double.PositiveInfinity;
        for (int i = 0; i < r.Length; i++)
            for (int j = i + 1; j < r.Length; j++)
                m = Math.Min(m, (r[i] - r[j]).Magnitude);
        return m;
    }

    private static Matrix<Complex> BlockAt(Complex[,] a, Complex[,] c, Complex q)
    {
        int d = a.GetLength(0);
        return Matrix<Complex>.Build.Dense(d, d, (r, s) => (a[r, s] + q * c[r, s]) / 2);
    }

    /// <summary>Gradient-free descent on the min-gap field toward a local coalescence q*. Public so the XXZ
    /// Δ-test reuses it to re-locate a diabolic as Δ shifts it (R-1).</summary>
    public static Complex GapRefine(Func<Complex, Complex[]> roots, Complex c, double cell)
    {
        double half = cell / 2, curGap = MinGap(roots(c));
        for (int it = 0; it < 40 && half > 1e-8; it++)
        {
            Complex best = c; double bestGap = curGap; bool moved = false;
            foreach (var off in new[]
            {
                new Complex(half, 0), new Complex(-half, 0), new Complex(0, half), new Complex(0, -half),
                new Complex(half, half), new Complex(half, -half), new Complex(-half, half), new Complex(-half, -half),
            })
            {
                double g = MinGap(roots(c + off));
                if (g < bestGap) { bestGap = g; best = c + off; moved = true; }
            }
            if (moved) { c = best; curGap = bestGap; } else half /= 2;
        }
        return c;
    }

    // classify the coalescing pair at q* by tracking the FULL block from q0=2 by continuity (R-4b/R-7): the
    // residual SET is monodromy-invariant (F_AT·F_residual are distinct factors, AT strands single-valued),
    // so SET membership survives any label permutations on the path. Returns whether the pair is
    // residual-residual, the merge λ (midpoint), and a λ-radius that encloses ONLY the pair.
    private static (bool pairIsResidual, Complex mergeLambda, double charRadius) ClassifyPair(
        Func<Complex, Complex[]> roots, Complex q0, Complex qd, HashSet<int> residualSet,
        bool restrictToResidual = false, int steps = 400)
    {
        var path = new Complex[steps + 1];
        for (int s = 0; s <= steps; s++) path[s] = q0 + (qd - q0) * ((double)s / steps);
        var traj = Monodromy.TrajectoryAlongPath(roots, path);
        var final = traj[steps];                       // final[startLabel] = position at q*

        // the coalescing pair = the two closest strands. restrictToResidual (N>=6): only residual start-labels
        // are eligible — at N>=6 the AT strands cross on dense curves, so the GLOBAL-closest pair would be an
        // AT pair even at a genuine residual coalescence, mis-flagging it AT-locked. The enclosing radius below
        // still measures distance to the nearest OTHER strand over ALL strands (so EpCharacter's Riesz window
        // excludes a near AT eigenvalue too).
        int ai = -1, bi = -1; double best = double.PositiveInfinity;
        for (int i = 0; i < final.Length; i++)
        {
            if (restrictToResidual && !residualSet.Contains(i)) continue;
            for (int j = i + 1; j < final.Length; j++)
            {
                if (restrictToResidual && !residualSet.Contains(j)) continue;
                double g = (final[i] - final[j]).Magnitude;
                if (g < best) { best = g; ai = i; bi = j; }
            }
        }
        bool pairResidual = residualSet.Contains(ai) && residualSet.Contains(bi);
        var mid = (final[ai] + final[bi]) / 2;
        double distOther = double.PositiveInfinity;     // nearest non-pair strand → enclosing radius
        for (int i = 0; i < final.Length; i++)
            if (i != ai && i != bi) distOther = Math.Min(distOther, (final[i] - mid).Magnitude);
        double radius = Math.Clamp(0.4 * distOther, 0.01, 0.5);
        return (pairResidual, mid, radius);
    }

    // The gap's power-law exponent approaching q* along +Re q: gap ∝ |t|^p.
    // p≈1 is an analytic-split candidate, not a Jordan verdict; p≈½ corroborates a square-root branch.
    // Analytic-defective collisions can split linearly; EpCharacter reads geo versus alg on the full sector.
    private static double GapScalingExponent(Func<Complex, Complex[]> roots, Complex qd)
    {
        var ts = new[] { 0.02, 0.01, 0.005, 0.0025, 0.00125 };
        var xs = new List<double>(); var ys = new List<double>();
        foreach (var t in ts)
        {
            double g = MinGap(roots(qd + new Complex(t, 0)));
            if (g > 1e-13) { xs.Add(Math.Log(t)); ys.Add(Math.Log(g)); }
        }
        if (xs.Count < 2) return double.NaN;
        double mx = xs.Average(), my = ys.Average(), num = 0, den = 0;
        for (int i = 0; i < xs.Count; i++) { num += (xs[i] - mx) * (ys[i] - my); den += (xs[i] - mx) * (xs[i] - mx); }
        return den == 0 ? double.NaN : num / den;
    }

    /// <summary>Find the path-k residual's DIABOLIC points: the gap-minima that pkmono's EP finder discards
    /// (their monodromy loop is the identity). Scans the q-region for full-block min-gap dips, refines each,
    /// and classifies it from below — pair-is-residual (continuity from q=2), identity-loop, gap-scaling
    /// exponent, and the EpCharacter verdict (Diabolic vs Defective). The N=4→N=5 forward-edge instrument:
    /// at path-3 it must re-find q_EP at λ=−4+iJ·2; at path-k≥4 it answers whether a within-block diabolic
    /// survives once the self-fold is gone (R-1/R-2 predict it generically does NOT). The q=0 super-branch is
    /// masked per-k (default 0.20, NOT the octic's path-3 0.18). Returns ALL coalescences with refined gap
    /// below <paramref name="gapTol"/>; the caller filters IsSemisimple for genuine diabolics.</summary>
    public static List<DiabolicPoint> FindDiabolics(int k, double reLo, double reHi, double imLo, double imHi,
        double cell, double mask = 0.20, double gapTol = 1e-3, double loopRadius = 0.004,
        bool residualOnly = false, int trackSteps = 160)
    {
        var (a, c) = BuildLinear(k + 1);
        var q0 = new Complex(2, 0);
        using var oneThread = OneThreadEach();     // residual numbers the roots at q0 in the order the solver returns them
        var (residual, _) = ResidualIndices(k, AllRootsAt(a, c, q0));
        var residualSet = new HashSet<int>(residual);
        // residualOnly (N>=6): rootsScan = the residual strands ONLY, tracked by continuity from q0=2, so the
        // AT-locked exact degeneracies (same-⟨n_XY⟩ strands coinciding on dense curves) never enter it. ALL the
        // local geometric reads near a candidate use it — the gap field, GapRefine, the gap-scaling exponent,
        // AND the monodromy loop (a full-block loop's nearest-neighbour tracking gets contaminated by the dense
        // AT near-degeneracies at N>=6, reading false transpositions even at a diabolic). rootsFull (the full
        // block) is used only by ClassifyPair, which self-tracks from q0 (so no nested re-tracking) and needs
        // the full spectrum for the AT-aware enclosing radius; it restricts the coalescing PAIR to residual
        // labels. For residualOnly=false rootsScan==rootsFull, so the original behaviour is unchanged.
        Func<Complex, Complex[]> rootsFull = qq => AllRootsAt(a, c, qq);
        Func<Complex, Complex[]> rootsScan = residualOnly
            ? (qq => ResidualRootsTrackedCore(a, c, residual, qq, trackSteps))
            : rootsFull;

        int nRe = Math.Max(1, (int)((reHi - reLo) / cell)), nIm = Math.Max(1, (int)((imHi - imLo) / cell));
        var gap = new double[nRe, nIm];
        Parallel.For(0, nRe, ir =>
        {
            double re = reLo + ir * cell + cell / 2;
            for (int ii = 0; ii < nIm; ii++)
            {
                var q = new Complex(re, imLo + ii * cell + cell / 2);
                gap[ir, ii] = q.Magnitude < mask ? double.NaN : MinGap(rootsScan(q));
            }
        });

        // candidate cells: a strict local minimum of the (smooth) gap field — a coalescence is a local min
        // that GapRefine drives toward 0. NO absolute threshold (a steep-slope diabolic has gap ~0.07 even at
        // the nearest cell, far above any cell-based cutoff; the q_EP nearest-cell gap is ~11.6·0.006); the
        // gapTol filter after refine rejects the avoided crossings. A smooth field has few local minima, so
        // this does not over-seed; the expensive classify runs only AFTER the gapTol filter.
        var seeds = new List<Complex>();
        for (int ir = 0; ir < nRe; ir++)
            for (int ii = 0; ii < nIm; ii++)
            {
                double g = gap[ir, ii];
                if (double.IsNaN(g)) continue;
                bool isMin = true;
                for (int dr = -1; dr <= 1 && isMin; dr++)
                    for (int di = -1; di <= 1; di++)
                    {
                        if (dr == 0 && di == 0) continue;
                        int jr = ir + dr, ji = ii + di;
                        if (jr < 0 || jr >= nRe || ji < 0 || ji >= nIm) continue;
                        if (!double.IsNaN(gap[jr, ji]) && gap[jr, ji] < g) { isMin = false; break; }
                    }
                if (isMin) seeds.Add(new Complex(reLo + ir * cell + cell / 2, imLo + ii * cell + cell / 2));
            }

        var result = new List<DiabolicPoint>();
        foreach (var seed in seeds)
        {
            var qd = residualOnly
                ? GapRefineResidualLocal(a, c, residual, seed, cell, trackSteps)   // local descent: no per-probe re-track from q0
                : GapRefine(rootsScan, seed, cell);
            if (qd.Magnitude < mask) continue;                                       // refined INTO the q=0 super-branch (the q^big pile-up where the block goes diagonal, all rates collapse onto -2/-6) - not a real coalescence
            if (result.Any(d => (d.QValue - qd).Magnitude < 2 * cell)) continue;     // dedupe
            double g = MinGap(rootsScan(qd));
            if (g > gapTol) continue;                                                // an avoided crossing, not a coalescence

            var (pairResidual, mergeLambda, charRadius) = ClassifyPair(rootsFull, q0, qd, residualSet, restrictToResidual: residualOnly);
            // the candidate's INTRINSIC monodromy is the small-radius loop (the r->0 limit). A dense path-k
            // neighbour (a defective EP next to a diabolic) only enters the loop at larger r, so a path-3-tuned
            // fixed 0.02 reads transposition even at a true diabolic (the Item-1 radius-sweep: identity at
            // r<=0.008 for the true diabolics, the EP entering at r>=0.012; the genuinely-defective control is
            // transposition down to r=0.002). loopRadius defaults small (0.004) to read the candidate itself.
            bool loopId = residualOnly
                ? ResidualLoopIsIdentity(a, c, residual, qd, loopRadius, 240, trackSteps)
                : Moved(Monodromy.Permutation(rootsScan, qd, loopRadius, 240)) == 0;
            double expo = GapScalingExponent(rootsScan, qd);
            var reading = EpCharacter.Characterize(BlockAt(a, c, qd), mergeLambda, charRadius);
            bool semisimple = reading.Kind == EpCharacter.EpKind.Diabolic;
            result.Add(new DiabolicPoint(qd, mergeLambda, semisimple, loopId, g, expo, pairResidual));
        }
        return result;
    }

    // ---- the EXACT residual roots (the path-6/N=7 fix): no nearest-match partition, no continuity tracking ----

    private static readonly object _exactLock = new();
    private static readonly Dictionary<int, (Complex[,] A, Complex[,] C, Matrix<Complex> URes, Matrix<Complex> UAt)> _exactCache = new();
    private static readonly Dictionary<int, Complex[,]> _zzGenCache = new();

    /// <summary>The ×2-cleared ZZ-frequency generator G for path-k: a diagonal SymDim × SymDim matrix with
    /// G[r,r] = −2i·zzDiag_r (the per-orbit ZZ weight from <see cref="F89PathKSeDeBlock.BuildZzFrequencyDiag"/>).
    /// In the ×2-cleared 2M = A + qC convention a reflection-invariant diagonal of physical value v contributes
    /// 2v to 2M (true for both orbit lengths d_r ∈ {1,2}), so the physical XXZ frequency −i·qΔ·zzDiag is carried
    /// by adding qΔ·G to A + qC. Cached per k.</summary>
    private static Complex[,] ZzGenerator(int k)
    {
        lock (_exactLock)
        {
            if (_zzGenCache.TryGetValue(k, out var g)) return g;
            var zz = F89PathKSeDeBlock.BuildZzFrequencyDiag(k + 1);
            int d = zz.Length;
            var gen = new Complex[d, d];
            for (int r = 0; r < d; r++) gen[r, r] = new Complex(0, -2.0 * zz[r]);
            _zzGenCache[k] = gen;
            return gen;
        }
    }

    // M_xxz(q,Δ) = (A + qC + qΔ·G)/2 in F89's mirror basis: the XY linear form A + qC plus the XXZ ZZ-frequency
    // term qΔ·G (G diagonal). At Δ=0 this is (A + qC)/2 = M(q).
    private static Matrix<Complex> XxzLinearAt(Complex[,] a, Complex[,] c, Complex[,] g, Complex q, double delta)
    {
        int d = a.GetLength(0);
        return Matrix<Complex>.Build.Dense(d, d, (r, s) => (a[r, s] + q * c[r, s] + q * delta * g[r, s]) / 2);
    }

    /// <summary>Per-k orthonormal split of the (SE,DE) S₂-block into the AT-locked invariant subspace U_AT
    /// (SymDim × AtDegree) and its orthogonal complement U_res (SymDim × F_d), via a full QR of the exact
    /// AT invariant-subspace basis (<see cref="F89AtFactorReconstruction.AtInvariantSubspaceBasis"/>).
    /// Because the AT subspace is M(q)-invariant for every q, the compression Uᴴ M(q) U is block-triangular
    /// (U_resᴴ M U_AT = 0), so eig(U_resᴴ M U_res) = the F_d residual roots and eig(U_ATᴴ M U_AT) = the AT
    /// roots, EXACTLY (only float-EVD limited). Cached; built once per k (the BigRational subspace solve is
    /// the cost). The hot scan path captures the tuple locally and never re-enters the cache (no Parallel race).</summary>
    private static (Complex[,] A, Complex[,] C, Matrix<Complex> URes, Matrix<Complex> UAt) ExactSetup(int k)
    {
        lock (_exactLock)
        {
            if (_exactCache.TryGetValue(k, out var cached)) return cached;
            var (a, c) = BuildLinear(k + 1);
            int n = a.GetLength(0);
            var raw = F89AtFactorReconstruction.AtInvariantSubspaceBasis(k);     // n × AtDegree, real
            int atDim = raw.GetLength(1);
            var qFull = Matrix<double>.Build.DenseOfArray(raw).QR(QRMethod.Full).Q;   // n × n orthonormal
            var uAtR = qFull.SubMatrix(0, n, 0, atDim);                          // first atDim cols span W_AT
            var uResR = qFull.SubMatrix(0, n, atDim, n - atDim);                 // the rest = complement (F_d)
            var uAt = Matrix<Complex>.Build.Dense(n, atDim, (r, s) => new Complex(uAtR[r, s], 0));
            var uRes = Matrix<Complex>.Build.Dense(n, n - atDim, (r, s) => new Complex(uResR[r, s], 0));
            var result = (a, c, uRes, uAt);
            _exactCache[k] = result;
            return result;
        }
    }

    // M(q) = (A + qC)/2 compressed onto the orthonormal columns of u: uᴴ M(q) u.
    private static Matrix<Complex> CompressionAt(Complex[,] a, Complex[,] c, Matrix<Complex> u, Complex q)
    {
        int n = a.GetLength(0);
        var m = Matrix<Complex>.Build.Dense(n, n, (r, s) => (a[r, s] + q * c[r, s]) / 2);
        return u.ConjugateTranspose() * m * u;
    }

    /// <summary>The F_d residual roots at q, computed EXACTLY as the eigenvalues of M(q) compressed onto the
    /// orthogonal complement of the AT-locked invariant subspace. AT-free by construction and tracking-free
    /// (a single F_d×F_d EVD per q). The robust replacement for <see cref="ResidualRootsTracked"/>, whose
    /// nearest-match partition and continuity tracking both break at the F_53 strand density of path-6 (N=7),
    /// manufacturing spurious gap-0 coalescences. Reproduces the F_d count 18/32/53 for k=4/5/6.</summary>
    public static Complex[] ResidualRootsExact(int k, Complex q)
    {
        var (a, c, uRes, _) = ExactSetup(k);
        return EigenvaluesOnly(CompressionAt(a, c, uRes, q));
    }

    /// <summary>The AT-locked roots at q (the complement reading of <see cref="ResidualRootsExact"/>): the
    /// eigenvalues of M(q) compressed onto the AT invariant subspace. All sit on the AT rate lines
    /// Re λ ∈ {−2, −6} (the ×2-cleared −4/−12). Used to validate the split AT ⊎ residual = full spectrum.</summary>
    public static Complex[] AtRootsExact(int k, Complex q)
    {
        var (a, c, _, uAt) = ExactSetup(k);
        return EigenvaluesOnly(CompressionAt(a, c, uAt, q));
    }

    /// <summary>The full XXZ (q, Δ) block spectrum in F89's mirror basis: eig of (A + qC + qΔ·G)/2, with G the
    /// ZZ-frequency generator (diagonal, −2i·zzDiag per orbit; the ×2-cleared image of the physical −i·qΔ·zzDiag
    /// frequency). No compression: this is the all-roots cross-check against the independently-built
    /// <see cref="XxzCoherenceBlock.SeDeSymSpectrum"/>, which pins the generator. At Δ=0 it is <see cref="AllRootsAt"/>.</summary>
    public static Complex[] AllRootsXxz(int k, Complex q, double delta)
    {
        var (a, c, _, _) = ExactSetup(k);
        return EigenvaluesOnly(XxzLinearAt(a, c, ZzGenerator(k), q, delta));
    }

    /// <summary>Eigenvalues of M_xxz(q,Δ) compressed onto the fixed Delta=0 AT complement.
    /// The compression is diagonalized directly, but its subspace is not generally invariant at Delta!=0.
    /// These are proposal roots, not certified full-block eigenvalues or coalescences.
    /// Full-block pair coalescence and correspondence to the proposal midpoint must precede character
    /// classification, using a strict tolerance independent of proposal-search tolerance.
    /// At Delta=0 this equals <see cref="ResidualRootsExact"/>.</summary>
    public static Complex[] ResidualRootsCompressedXxz(int k, Complex q, double delta)
    {
        var (a, c, uRes, _) = ExactSetup(k);
        var m = XxzLinearAt(a, c, ZzGenerator(k), q, delta);
        return EigenvaluesOnly(uRes.ConjugateTranspose() * m * uRes);
    }

    /// <summary>The path-k diabolic hunt on the EXACT residual roots (<see cref="ResidualRootsExact"/>): the
    /// path-6/N=7 replacement for <see cref="FindDiabolics"/> with residualOnly. Same gap-field → seed →
    /// refine → classify pipeline, but the roots function is the exact complement compression, so every
    /// reported coalescence is a genuine F_d (H_B-mixed) one (PairIsResidual = true by construction), with no
    /// AT-flood and no tracking-collision artifacts. The enclosing radius for the EpCharacter reading is
    /// measured against the FULL block (so the Riesz window still excludes a near AT eigenvalue).</summary>
    public static List<DiabolicPoint> FindDiabolicsExact(int k, double reLo, double reHi, double imLo, double imHi,
        double cell, double mask = 0.20, double gapTol = 1e-3, double loopRadius = 0.004)
    {
        var (a, c, uRes, _) = ExactSetup(k);                                 // primes the cache; captured locally
        Func<Complex, Complex[]> roots = q => EigenvaluesOnly(CompressionAt(a, c, uRes, q));
        Func<Complex, Complex[]> rootsFull = qq => AllRootsAt(a, c, qq);     // for the AT-aware enclosing radius

        int nRe = Math.Max(1, (int)((reHi - reLo) / cell)), nIm = Math.Max(1, (int)((imHi - imLo) / cell));
        var gap = new double[nRe, nIm];
        using (OneThreadEach())
        Parallel.For(0, nRe, ir =>
        {
            double re = reLo + ir * cell + cell / 2;
            for (int ii = 0; ii < nIm; ii++)
            {
                var q = new Complex(re, imLo + ii * cell + cell / 2);
                gap[ir, ii] = q.Magnitude < mask ? double.NaN : MinGap(roots(q));
            }
        });

        var seeds = new List<Complex>();                                     // strict local minima of the gap field
        for (int ir = 0; ir < nRe; ir++)
            for (int ii = 0; ii < nIm; ii++)
            {
                double g = gap[ir, ii];
                if (double.IsNaN(g)) continue;
                bool isMin = true;
                for (int dr = -1; dr <= 1 && isMin; dr++)
                    for (int di = -1; di <= 1; di++)
                    {
                        if (dr == 0 && di == 0) continue;
                        int jr = ir + dr, ji = ii + di;
                        if (jr < 0 || jr >= nRe || ji < 0 || ji >= nIm) continue;
                        if (!double.IsNaN(gap[jr, ji]) && gap[jr, ji] < g) { isMin = false; break; }
                    }
                if (isMin) seeds.Add(new Complex(reLo + ir * cell + cell / 2, imLo + ii * cell + cell / 2));
            }

        var result = new List<DiabolicPoint>();
        foreach (var seed in seeds)
        {
            var qd = GapRefine(roots, seed, cell);
            if (qd.Magnitude < mask) continue;
            if (result.Any(d => (d.QValue - qd).Magnitude < 2 * cell)) continue;       // dedupe
            var rr = roots(qd);
            double g = MinGap(rr);
            if (g > gapTol) continue;                                                  // an avoided crossing, not a coalescence

            int ai = -1, bi = -1; double best = double.PositiveInfinity;               // the coalescing pair
            for (int i = 0; i < rr.Length; i++)
                for (int j = i + 1; j < rr.Length; j++)
                {
                    double gg = (rr[i] - rr[j]).Magnitude;
                    if (gg < best) { best = gg; ai = i; bi = j; }
                }
            var mergeLambda = (rr[ai] + rr[bi]) / 2;
            double distOther = double.PositiveInfinity;                                // nearest non-pair strand (full block)
            foreach (var z in rootsFull(qd))
            {
                double dd = (z - mergeLambda).Magnitude;
                if (dd > best * 1.5) distOther = Math.Min(distOther, dd);
            }
            double charRadius = Math.Clamp(0.4 * distOther, 0.01, 0.5);

            bool loopId = Moved(Monodromy.Permutation(roots, qd, loopRadius, 240)) == 0;
            double expo = GapScalingExponent(roots, qd);
            var reading = EpCharacter.Characterize(BlockAt(a, c, qd), mergeLambda, charRadius);
            bool semisimple = reading.Kind == EpCharacter.EpKind.Diabolic;
            result.Add(new DiabolicPoint(qd, mergeLambda, semisimple, loopId, g, expo, PairIsResidual: true));
        }
        return result;
    }

    // ================= The R-ODD sector (the sectorbraid arc's deep-loci probe) =================

    private static readonly object _exactOddLock = new();
    private static readonly Dictionary<int, (Complex[,] A, Complex[,] C, Matrix<Complex> URes, Matrix<Complex> UAt)> _exactOddCache = new();

    /// <summary>Per-k orthonormal machinery of the R-ODD sector of the FULL (SE,DE) block, PHYSICAL scale
    /// (the R-even story is <see cref="ExactSetup"/> on the ×2-cleared S₂-sym block, whose eigenvalues need
    /// the /2; here eig(A + qC) IS the physical R-odd spectrum). A, C are the R-odd compression of the full
    /// pencil L(q) = A + qC in the HS-orthonormal 2-cycle coordinates of
    /// <see cref="F89PathKSeDeBlock.ROddBasis"/> (metric-safe, unlike the orbit-sum basis); U_res / U_AT
    /// split the sector into the exact q-independent AT-locked invariant subspace
    /// (<see cref="F89AtFactorReconstruction.ROddAtInvariantSubspaceBasis"/>, may be empty) and its
    /// orthogonal complement, the R-odd RESIDUAL. Cached per k; the hot scan path captures the tuple
    /// locally (no Parallel race).</summary>
    private static (Complex[,] A, Complex[,] C, Matrix<Complex> URes, Matrix<Complex> UAt) ExactSetupROdd(int k)
    {
        lock (_exactOddLock)
        {
            if (_exactOddCache.TryGetValue(k, out var cached)) return cached;
            int nBlock = k + 1;
            var uCols = F89PathKSeDeBlock.ROddBasis(nBlock);                      // fullDim × d, real orthonormal
            var aFull = F89PathKSeDeBlock.BuildFullBlock(nBlock, Complex.Zero);   // A = L(0), the dephasing diagonal
            var oneFull = F89PathKSeDeBlock.BuildFullBlock(nBlock, Complex.One);  // L(1) = A + C
            int nb = aFull.GetLength(0), d = uCols.GetLength(1);

            var u = Matrix<Complex>.Build.Dense(nb, d, (r, s) => new Complex(uCols[r, s], 0));
            var aM = Matrix<Complex>.Build.Dense(nb, nb, (r, s) => aFull[r, s]);
            var cM = Matrix<Complex>.Build.Dense(nb, nb, (r, s) => oneFull[r, s] - aFull[r, s]);
            var aOdd = (u.ConjugateTranspose() * aM * u).ToArray();
            var cOdd = (u.ConjugateTranspose() * cM * u).ToArray();

            var raw = F89AtFactorReconstruction.ROddAtInvariantSubspaceBasis(k);  // d × atOddDim (may be 0)
            int atDim = raw.GetLength(1);
            Matrix<Complex> uRes, uAt;
            if (atDim == 0)
            {
                uAt = Matrix<Complex>.Build.Dense(d, 0);
                uRes = Matrix<Complex>.Build.DenseIdentity(d);
            }
            else
            {
                var qFull = Matrix<double>.Build.DenseOfArray(raw).QR(QRMethod.Full).Q;   // d × d orthonormal
                var uAtR = qFull.SubMatrix(0, d, 0, atDim);
                var uResR = qFull.SubMatrix(0, d, atDim, d - atDim);
                uAt = Matrix<Complex>.Build.Dense(d, atDim, (r, s) => new Complex(uAtR[r, s], 0));
                uRes = Matrix<Complex>.Build.Dense(d, d - atDim, (r, s) => new Complex(uResR[r, s], 0));
            }
            var result = (aOdd, cOdd, uRes, uAt);
            _exactOddCache[k] = result;
            return result;
        }
    }

    // The R-odd sector block at q, PHYSICAL scale (no /2; contrast BlockAt for the ×2-cleared sym block).
    private static Matrix<Complex> BlockAtOdd(Complex[,] a, Complex[,] c, Complex q)
    {
        int d = a.GetLength(0);
        return Matrix<Complex>.Build.Dense(d, d, (r, s) => a[r, s] + q * c[r, s]);
    }

    /// <summary>The R-ODD residual roots at q: the eigenvalues of the R-odd sector block compressed onto the
    /// orthogonal complement of the exact q-independent R-odd AT-locked invariant subspace. The R-odd
    /// counterpart of <see cref="ResidualRootsExact"/> (which reads the R-even residual, F_18 at N=5);
    /// AT-free by construction and tracking-free.</summary>
    public static Complex[] ResidualRootsExactROdd(int k, Complex q)
    {
        var (a, c, uRes, _) = ExactSetupROdd(k);
        return EigenvaluesOnly(uRes.ConjugateTranspose() * BlockAtOdd(a, c, q) * uRes);
    }

    /// <summary>The R-ODD AT-locked roots at q (the complement reading of
    /// <see cref="ResidualRootsExactROdd"/>). The invariant SUBSPACE is q-independent; the roots on it are
    /// q-LINEAR, λ(q) = r0 + q·(2i·s) with the rate rung r0 ∈ {−2, −6} pinned and s a real eigenvalue of
    /// the restricted hopping (at real q the rate is locked, the frequency scales with q; off the real axis
    /// Re λ = r0 − 2·Im(q)·s leaves the rung, exactly the R-7 scope note's drift). Empty if the R-odd
    /// sector carries no AT-locked invariant subspace.</summary>
    public static Complex[] AtRootsExactROdd(int k, Complex q)
    {
        var (a, c, _, uAt) = ExactSetupROdd(k);
        if (uAt.ColumnCount == 0) return Array.Empty<Complex>();
        return EigenvaluesOnly(uAt.ConjugateTranspose() * BlockAtOdd(a, c, q) * uAt);
    }

    /// <summary>All R-ODD sector roots at q (AT ⊎ residual; the full-block spectrum is these united with the
    /// R-even <see cref="AllRootsAt"/>).</summary>
    public static Complex[] AllRootsROdd(int k, Complex q)
    {
        var (a, c, _, _) = ExactSetupROdd(k);
        return EigenvaluesOnly(BlockAtOdd(a, c, q));
    }

    /// <summary>The EpCharacter reading on the full R-odd sector at physical (q, λ), in the
    /// HS-orthonormal R-odd basis. The radius must enclose only the target cluster.</summary>
    public static EpCharacter.Reading CharacterizeAtROdd(int k, Complex q, Complex lambda, double radius = 0.1)
    {
        var (a, c, _, _) = ExactSetupROdd(k);
        return EpCharacter.Characterize(BlockAtOdd(a, c, q), lambda, radius);
    }

    /// <summary>The character and separate dephase/hop scalar-departures on the target cluster of
    /// the full R-odd sector, in its HS-orthonormal basis and at physical q. The radius must isolate
    /// that cluster. Both pencil parts retain the full sector, including any AT subspace.</summary>
    public static EpCharacter.PencilReading CharacterizePencilAtROdd(int k, Complex q, Complex lambda, double radius = 0.1)
    {
        var (a, c, _, _) = ExactSetupROdd(k);
        var dephase = BlockAtOdd(a, c, Complex.Zero);
        var zero = new Complex[a.GetLength(0), a.GetLength(1)];
        var hop = BlockAtOdd(zero, c, q);
        return EpCharacter.CharacterizePencil(dephase, hop, lambda, radius);
    }

    /// <summary>The R-ODD diabolic/defective hunt on the exact R-odd residual roots: the same gap-field →
    /// seed → refine → classify pipeline as <see cref="FindDiabolicsExact"/> (which scans the R-EVEN
    /// residual), with the EpCharacter reading and the enclosing radius measured against the R-odd sector
    /// block (HS-orthonormal 2-cycle coordinates, so the Riesz character reading is metric-safe). The
    /// sectorbraid arc's R-ODD DEEP-LOCI PROBE: it completes the deep-loci enumeration across both R
    /// parities and decides whether the fold-resultant certificate on F_18 (R-even) suffices or the R-odd
    /// residual factor needs its own.</summary>
    public static List<DiabolicPoint> FindDiabolicsExactROdd(int k, double reLo, double reHi, double imLo, double imHi,
        double cell, double mask = 0.20, double gapTol = 1e-3, double loopRadius = 0.004)
    {
        var (a, c, uRes, _) = ExactSetupROdd(k);                              // primes the cache; captured locally
        Func<Complex, Complex[]> roots = q =>
            EigenvaluesOnly(uRes.ConjugateTranspose() * BlockAtOdd(a, c, q) * uRes);
        Func<Complex, Complex[]> rootsFull = qq => EigenvaluesOnly(BlockAtOdd(a, c, qq));

        int nRe = Math.Max(1, (int)((reHi - reLo) / cell)), nIm = Math.Max(1, (int)((imHi - imLo) / cell));
        var gap = new double[nRe, nIm];
        using (OneThreadEach())
        Parallel.For(0, nRe, ir =>
        {
            double re = reLo + ir * cell + cell / 2;
            for (int ii = 0; ii < nIm; ii++)
            {
                var q = new Complex(re, imLo + ii * cell + cell / 2);
                gap[ir, ii] = q.Magnitude < mask ? double.NaN : MinGap(roots(q));
            }
        });

        var seeds = new List<Complex>();                                     // strict local minima of the gap field
        for (int ir = 0; ir < nRe; ir++)
            for (int ii = 0; ii < nIm; ii++)
            {
                double g = gap[ir, ii];
                if (double.IsNaN(g)) continue;
                bool isMin = true;
                for (int dr = -1; dr <= 1 && isMin; dr++)
                    for (int di = -1; di <= 1; di++)
                    {
                        if (dr == 0 && di == 0) continue;
                        int jr = ir + dr, ji = ii + di;
                        if (jr < 0 || jr >= nRe || ji < 0 || ji >= nIm) continue;
                        if (!double.IsNaN(gap[jr, ji]) && gap[jr, ji] < g) { isMin = false; break; }
                    }
                if (isMin) seeds.Add(new Complex(reLo + ir * cell + cell / 2, imLo + ii * cell + cell / 2));
            }

        var result = new List<DiabolicPoint>();
        foreach (var seed in seeds)
        {
            var qd = GapRefine(roots, seed, cell);
            if (qd.Magnitude < mask) continue;
            if (result.Any(d => (d.QValue - qd).Magnitude < 2 * cell)) continue;       // dedupe
            var rr = roots(qd);
            double g = MinGap(rr);
            if (g > gapTol) continue;                                                  // an avoided crossing, not a coalescence

            int ai = -1, bi = -1; double best = double.PositiveInfinity;               // the coalescing pair
            for (int i = 0; i < rr.Length; i++)
                for (int j = i + 1; j < rr.Length; j++)
                {
                    double gg = (rr[i] - rr[j]).Magnitude;
                    if (gg < best) { best = gg; ai = i; bi = j; }
                }
            var mergeLambda = (rr[ai] + rr[bi]) / 2;
            double distOther = double.PositiveInfinity;                                // nearest non-pair strand (R-odd sector)
            foreach (var z in rootsFull(qd))
            {
                double dd = (z - mergeLambda).Magnitude;
                if (dd > best * 1.5) distOther = Math.Min(distOther, dd);
            }
            double charRadius = Math.Clamp(0.4 * distOther, 0.01, 0.5);

            bool loopId = Moved(Monodromy.Permutation(roots, qd, loopRadius, 240)) == 0;
            double expo = GapScalingExponent(roots, qd);
            var reading = EpCharacter.Characterize(BlockAtOdd(a, c, qd), mergeLambda, charRadius);
            bool semisimple = reading.Kind == EpCharacter.EpKind.Diabolic;
            result.Add(new DiabolicPoint(qd, mergeLambda, semisimple, loopId, g, expo, PairIsResidual: true));
        }
        return result;
    }

    /// <summary>One real-axis PT-breaking point of a path-k residual: the real coupling <paramref name="QStar"/>
    /// where the sector's REAL eigenvalue count jumps (two real strands merging into a conjugate pair, or a
    /// conjugate pair touching down), the merged eigenvalue read from the AT-aware defective-anywhere probe,
    /// its verdict, and the raw counts either side of the jump.</summary>
    public sealed record PtBreakPoint(
        double QStar, Complex Lambda, bool IsDefective, double MinDefectiveGap,
        int RealCountBelow, int RealCountAbove);

    /// <summary>The real-axis SEED CENSUS instrument: find real defective EPs of the (1,2) block by the
    /// PT-breaking COUNT CHANGE, not by a gap field. At odd N the reflection sectors are self-conjugate
    /// (the reflection keeps the sign Σ there, F89_PATH_K_DIABOLIC), so at real q the residual spectrum is
    /// real-or-conjugate-paired and a real defective EP is a PT-breaking point: two REAL eigenvalues merge
    /// and leave the axis as a conjugate pair, so the REAL-root count of the residual jumps by 2. Counting
    /// is global and therefore IMMUNE to the closest-pair masking that hides √-EPs from the gap-field scans
    /// at F_53/F_116 strand density (the at_masking trap; the R-even N=7 gap scan misses the known seed
    /// q* = 1.5148, which this instrument must find — the validation gate). Sweep the real axis, bisect each
    /// count change to ~1e-7, then classify the locus AT-aware on the RAW (1,2) block via
    /// <see cref="SectorEpProbe.ProbeDefectiveAnywhere"/> (parity-blind confirmation; the parity label comes
    /// from which residual's count jumped). THREE BLIND SPOTS. Two are harmless for the seed census: a diabolic
    /// TANGENCY (a conjugate pair grazing the axis and leaving again, e.g. the N=9 onset at q ≈ 0.4755)
    /// changes the count only AT the point, not net across it, so it is invisible on a grid; and real-real
    /// semisimple CROSSINGS leave the count unchanged. Both are diabolic (silent), not seeds. The third is not: two opposite changes inside one
    /// step cancel, and both are seeds (R-even, N=11, q = 1.414737 and 1.418050, at the census's step 0.01). What
    /// the scan DOES see is every real↔complex transition that is net over a step, and at those the merge is the pseudo-Hermitian
    /// PT-breaking point, generically defective — exactly the seed species.</summary>
    public static List<PtBreakPoint> FindRealDefectiveByCountChange(int k, bool rOdd,
        double qLo, double qHi, double step, double imTol = 1e-6)
    {
        Func<double, Complex[]> roots = rOdd
            ? q => ResidualRootsExactROdd(k, new Complex(q, 0))
            : q => ResidualRootsExact(k, new Complex(q, 0));
        int Count(double q) => roots(q).Count(z => Math.Abs(z.Imaginary) < imTol);

        var grid = new List<double> { qLo };
        for (double q = qLo + step; q <= qHi + 1e-12; q += step) grid.Add(q);
        var counts = new int[grid.Count];
        using (OneThreadEach())
        Parallel.For(0, grid.Count, i => counts[i] = Count(grid[i]));

        var result = new List<PtBreakPoint>();
        int prev = counts[0];
        for (int i = 1; i < grid.Count; i++)
        {
            double q = grid[i];
            int cur = counts[i];
            if (cur != prev)
            {
                double lo = q - step, hi = q;
                for (int it = 0; it < 45 && hi - lo > 1e-7; it++)
                {
                    double mid = 0.5 * (lo + hi);
                    if (Count(mid) == prev) lo = mid; else hi = mid;
                }
                double qStar = 0.5 * (lo + hi);
                var reading = SectorEpProbe.ProbeDefectiveAnywhere(k + 1, 1, 2, new Complex(qStar, 0));
                result.Add(new PtBreakPoint(qStar, reading.DefectiveCenter, reading.HasDefective,
                    reading.MinDefectiveGap, prev, cur));
            }
            prev = cur;
        }
        return result;
    }

    /// <summary>The full EpCharacter reading of the path-k residual block at (q, λ): the load-bearing
    /// discriminant (R-3) that separates a genuine DIABOLIC (semisimple, geo=alg, departure≈0) from a
    /// DEFECTIVE EP (Jordan block, geo&lt;alg) and from an avoided crossing (an identity loop alone cannot).
    /// Reuses the Riesz-projector classifier on the full block M=(A+qC)/2; <paramref name="radius"/> must
    /// enclose only the cluster at λ. The standalone entry point behind FindDiabolics' IsSemisimple.</summary>
    public static EpCharacter.Reading CharacterizeAt(int k, Complex q, Complex lambda, double radius = 0.1)
    {
        var (a, c) = BuildLinear(k + 1);
        return EpCharacter.Characterize(BlockAt(a, c, q), lambda, radius);
    }

    /// <summary>True iff the path-k residual block has a SEMISIMPLE (diabolic) repeated eigenvalue at (q, λ):
    /// EpCharacter reads Diabolic (eigenvectors stay independent). False for a defective EP or a simple
    /// eigenvalue. See <see cref="CharacterizeAt"/>.</summary>
    public static bool IsSemisimpleAt(int k, Complex q, Complex lambda, double radius = 0.1)
        => CharacterizeAt(k, q, lambda, radius).Kind == EpCharacter.EpKind.Diabolic;

    /// <summary>The Theorem-A twin-scalar (D-half) reading at a coalescence (q, λ) of the (wKet, wBra) chain
    /// coherence block, in the RAW HS-ORTHONORMAL |a⟩⟨b| basis (<see cref="WeightCoherenceBlock.Build"/>), where
    /// the dephasing is manifestly the diagonal −2·n_diff. The pencil L(q) = A + q·C is split into its DEPHASE
    /// part A = L(0) (the q-independent diagonal) and HOP part q·C = L(q) − L(0); the coalescing 2-plane is
    /// taken by the Riesz projector at λ and the scalar-departures of the two restrictions measured. A diabolic
    /// is "twin-scalar" iff the DEPHASE restriction is scalar (the two coalescing directions carry equal
    /// dephasing rates).
    ///
    /// <para>IMPORTANT (metric): "is D scalar on the coalescing plane" is an INNER-PRODUCT-dependent question, so
    /// it MUST be computed in an HS-orthonormal basis. The ×2-cleared S₂-symmetric block
    /// (<see cref="F89PathKSeDeBlock.BuildTwoTimesSymBlock"/>, used for the eigenvalue/Galois/monodromy work) is
    /// a NON-orthonormal orbit-sum basis (reflection orbits of size 1 or 2 give metric diag(1,2)); restricting D
    /// there reports a spurious non-scalarity at odd nBlock. This raw-coherence path avoids that. Eigenvalues are
    /// similarity-invariant, so <see cref="ResidualRootsExact"/> / the diabolic loci are unaffected; only this
    /// metric-sensitive D-half diagnostic requires the orthonormal basis. <paramref name="radius"/> must enclose
    /// only the coalescing pair (confirm the reading's Algebraic = 2).</para></summary>
    public static EpCharacter.PencilReading CharacterizeCoherencePencilAt(int n, int wKet, int wBra,
        Complex q, Complex lambda, double radius = 0.0)
    {
        var dephase = Matrix<Complex>.Build.DenseOfArray(WeightCoherenceBlock.Build(n, wKet, wBra, Complex.Zero));
        var full = Matrix<Complex>.Build.DenseOfArray(WeightCoherenceBlock.Build(n, wKet, wBra, q));
        var hop = full - dephase;                            // q·C, the coherent part at this q
        if (radius <= 0)                                     // auto-size to enclose ONLY the coalescing pair
        {
            var dists = EigenvaluesOnly(full).Select(z => (z - lambda).Magnitude).OrderBy(x => x).ToArray();
            double third = dists.Length > 2 ? dists[2] : 1.0;    // distance to the nearest non-pair eigenvalue
            radius = Math.Clamp(0.4 * third, 0.005, 0.5);
        }
        return EpCharacter.CharacterizePencil(dephase, hop, lambda, radius);
    }

    public sealed record ScanResult(
        int K, int NBlock, int BlockDim, int ResidualDim, int AtDim, Complex Q0,
        Complex[] ResidualRoots, IReadOnlyList<(Complex Q, int A, int B, int[] MovedResidual)> Eps,
        IReadOnlyList<(int A, int B)> Edges, int Components, int Largest, int[] StrandComponent,
        int[] FoldPartner);

    /// <summary>Scan the q-region for the path-k residual's branch points, lasso each from q0, and union-find
    /// the transposition graph on the residual strands. Connected ⟺ Gal(F_d) = S_d reconstructed from below.</summary>
    public static ScanResult Scan(int k, double reLo, double reHi, double imLo, double imHi, double cell, Complex q0)
    {
        int nBlock = k + 1;
        var (a, c) = BuildLinear(nBlock);
        int blockDim = a.GetLength(0);
        Func<Complex, Complex[]> roots = qq => AllRootsAt(a, c, qq);

        using var oneThread = OneThreadEach();     // the strands are numbered in the order the solver returns the roots at q0
        var r0 = roots(q0);
        var (residual, at) = ResidualIndices(k, r0);
        int rd = residual.Length;
        var pos = new Dictionary<int, int>();
        for (int p = 0; p < rd; p++) pos[residual[p]] = p;             // residual start-index → 0..rd−1
        var residualRoots = residual.Select(i => r0[i]).ToArray();

        var eps = FindBranchPoints(roots, reLo, reHi, imLo, imHi, cell);
        var perms = new int[eps.Count][];
        Parallel.For(0, eps.Count, j =>
            perms[j] = Monodromy.PermutationAlongPath(roots, DetourLasso(q0, eps[j], radius: 0.02)));

        var epInfo = new List<(Complex, int, int, int[])>();
        var edges = new List<(int, int)>();
        var uf = Enumerable.Range(0, rd).ToArray();
        int Find(int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; }

        for (int j = 0; j < eps.Count; j++)
        {
            var perm = perms[j];
            var moved = Enumerable.Range(0, perm.Length).Where(i => perm[i] != i).ToList();
            var movedResidual = moved.Where(pos.ContainsKey).Select(i => pos[i]).OrderBy(x => x).ToArray();
            // Union within each cycle of perm restricted to the residual strands. A clean lasso nets one
            // transposition; a lasso that encloses a near-degenerate EP cluster nets a product of cycles, and
            // each cycle still certifies its strands share a monodromy orbit (so union within it). Only an
            // AT-strand graze (a tracking near-degeneracy, AT roots are single-valued and must not move) is
            // rejected. Denser path-k spectra hit such grazes more, so this is more robust than requiring a
            // single clean cycle, and it stays valid (re-validated: path-3 still reconstructs a clean S_8).
            if (moved.Count >= 2 && moved.All(pos.ContainsKey))
            {
                foreach (var cyc in ResidualCycles(perm, pos))
                    for (int m = 1; m < cyc.Length; m++)
                    {
                        edges.Add((cyc[0], cyc[m]));
                        uf[Find(cyc[0])] = Find(cyc[m]);
                    }
                epInfo.Add((eps[j], movedResidual.Length > 0 ? movedResidual[0] : -1,
                            movedResidual.Length > 0 ? movedResidual[^1] : -1, movedResidual));
            }
            else epInfo.Add((eps[j], -1, -1, movedResidual));
        }

        int comps = Enumerable.Range(0, rd).Select(Find).Distinct().Count();
        var sizes = new Dictionary<int, int>();
        for (int i = 0; i < rd; i++) { int rt = Find(i); sizes[rt] = sizes.GetValueOrDefault(rt) + 1; }
        return new ScanResult(k, nBlock, blockDim, rd, at.Length, q0, residualRoots, epInfo, edges,
            comps, sizes.Count == 0 ? 0 : sizes.Values.Max(), Enumerable.Range(0, rd).Select(Find).ToArray(),
            FoldPartners(residualRoots, nBlock));
    }
}
