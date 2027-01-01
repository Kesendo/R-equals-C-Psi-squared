using System.Globalization;
using System.IO;
using System.Text;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.CoherenceBlocks;
using RCPsiSquared.Core.Confirmations;
using RCPsiSquared.Core.Decomposition;
using RCPsiSquared.Core.Decomposition.Views;
using RCPsiSquared.Core.F1;
using RCPsiSquared.Core.F71;
using RCPsiSquared.Core.F86;
using RCPsiSquared.Core.F86.Item1Derivation;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.OpenArcs;
using RCPsiSquared.Core.Resonance;
using RCPsiSquared.Core.Symmetry;
using RCPsiSquared.Diagnostics.F87;
using RCPsiSquared.Diagnostics.Foundation;
using RCPsiSquared.Diagnostics.Knowledge;
using RCPsiSquared.Visualization.Inspection;

namespace RCPsiSquared.Cli.Commands;

/// <summary>The terminal-side Object Manager: walks an <see cref="IInspectable"/> root and
/// emits an indented tree, JSON file, or both. Roots are selected via <c>--root</c>; depth
/// of expansion via <c>--max-depth</c> (default 4, or 1 for <c>--root f86</c> to avoid
/// firing heavy witness computes at full breadth); an optional <c>--q-sweep</c> attaches
/// the L_eff Q-sweep view (3D / 4D structure with EVD per Q) under the root for free.
/// Pass <c>--claim &lt;ClassName&gt;</c> instead of <c>--root</c> to render a single
/// registered Claim from the typed-knowledge registry without instantiating any root
/// knowledge base. Pass <c>--draw</c> to draw leaf payloads as ASCII art (vector bars,
/// matrix heatmap, curve plot) under each node instead of only their shape tag.
/// </summary>
public static class InspectCommand
{
    public static int Run(string[] args)
    {
        var p = new ArgParser(args);
        p.RequireNoPositional();

        // --claim short-circuit: render a single registered Claim, no root knowledge base.
        string? claimName = p.OptionalString("claim");
        if (claimName is not null) return RunClaim(p, claimName);

        string rootKind = p.OptionalString("root") ?? "fourmode";
        var entry = Catalog.FirstOrDefault(e => e.Name == rootKind)
            ?? throw new ArgumentException(
                $"unknown root: {rootKind}; known: {string.Join(", ", Catalog.Select(e => e.Name))}");

        // N is required only for roots that consume the global --N (fourmode, f71, mirror, …);
        // the qudit and world roots carry their own dimensions, so they run without --N.
        // If such a root is handed an explicit --N it is silently ignored; warn once on stderr
        // so a caller does not believe the flag did anything (ArgParser.HasFlag tells us the
        // flag was actually passed, as opposed to its synthesized default). A handful of
        // RequiresN:false roots DO honour an optionally-passed --N (e.g. decoder, whose witness
        // size changes with N); those are flagged HonorsOptionalN and stay silent — the value
        // was used, so claiming it was ignored would be a lie.
        if (!entry.RequiresN && !entry.HonorsOptionalN && p.HasFlag("N"))
            Console.Error.WriteLine(
                $"note: --N is not used by root '{entry.Name}' (it carries its own dimensions; ignored).");
        int N = entry.RequiresN ? p.RequireInt("N") : (p.OptionalDouble("N") is { } nv ? (int)nv : 1);
        bool withQSweep = p.HasFlag("q-sweep");
        string? exportJson = p.OptionalString("export-json");
        bool withMeasured = p.HasFlag("with-measured");
        int? qGridPoints = p.OptionalDouble("q-grid-points") is { } v ? (int)v : null;
        var ctx = new InspectRootContext(p, N, withQSweep, withMeasured, qGridPoints);

        int maxDepth = (int)(p.OptionalDouble("max-depth") ?? entry.DefaultDepth);
        IInspectable root = entry.Factory(ctx);

        bool wroteSomething = false;

        if (exportJson is not null)
        {
            InspectionJsonExporter.WriteToFile(root, exportJson);
            Console.Error.WriteLine($"# wrote JSON to {exportJson}");
            wroteSomething = true;
        }

        // Print tree to stdout if no export, OR if both export and tree are wanted (export
        // doesn't suppress the tree by default; --json-only suppresses).
        bool jsonOnly = p.HasFlag("json-only");
        if (!jsonOnly)
        {
            Console.WriteLine(ConsoleTreeRenderer.Render(root, maxDepth, drawPayloads: p.HasFlag("draw")));
            wroteSomething = true;
        }

        return wroteSomething ? 0 : 2;
    }

    private static F1KnowledgeBase BuildF1Root(ArgParser p, int N)
    {
        int? bondCount = p.OptionalDouble("bond-count") is { } bv ? (int)bv : null;
        int? d2 = p.OptionalDouble("degree-squared-sum") is { } dv ? (int)dv : null;
        return new F1KnowledgeBase(N, bondCount, d2);
    }

    private static F87KnowledgeBase BuildF87Root(ArgParser p, int N)
    {
        double j = p.OptionalDouble("J") ?? 1.0;
        double gamma = p.OptionalDouble("gamma") ?? 0.05;
        var chain = new ChainSystem(N, J: j, GammaZero: gamma);
        return new F87KnowledgeBase(chain);
    }

    private static Pi2KnowledgeBase BuildPi2Root(ArgParser p, int N)
    {
        double j = p.OptionalDouble("J") ?? 1.0;
        double gamma = p.OptionalDouble("gamma") ?? 0.05;
        var chain = new ChainSystem(N, J: j, GammaZero: gamma);
        return new Pi2KnowledgeBase(chain);
    }

    /// <summary>The live-data root: one <see cref="MirrorSystem"/> (the conductor's stand) built
    /// from <c>--N --J --gamma --htype XY|Heisenberg --topology chain|star|ring</c>, surfacing its
    /// voices (slow modes with Δ-portfolios, the F1 palindrome, the clock's two hands) as a tree.
    /// Not a Claim from the registry; built on demand. N is capped at 7 (joint-popcount blocked
    /// spectrum). Pair with <c>--draw</c> to draw the mode portfolios as bars.</summary>
    private static IInspectable BuildMirrorRoot(ArgParser p, int N)
    {
        if (N < 1 || N > 7)
            throw new ArgumentException($"--root mirror needs N in 1..7 (joint-popcount blocked spectrum); got {N}");
        double j = p.OptionalDouble("J") ?? 1.0;
        double gamma = p.OptionalDouble("gamma") ?? 0.1;
        var htype = (p.OptionalString("htype") ?? "XY").ToLowerInvariant() switch
        {
            "heisenberg" or "heis" => HamiltonianType.Heisenberg,
            _ => HamiltonianType.XY,
        };
        var topo = (p.OptionalString("topology") ?? "chain").ToLowerInvariant() switch
        {
            "star" => TopologyKind.Star,
            "ring" => TopologyKind.Ring,
            _ => TopologyKind.Chain,
        };
        var hamiltonian = new ChainSystem(N, j, gamma, htype, topo).BuildHamiltonian();
        var channels = Enumerable.Range(0, N).Select(l => new ChannelRate($"q{l}", gamma)).ToList();
        return new MirrorSystem(N, hamiltonian, channels);
    }

    /// <summary>The conjugate-composite fixed line AS AN OBJECT: build the system (the x/y/z frame)
    /// exactly as --root mirror does, then return the <see cref="SelfMirrorObject"/> that inherits it.
    /// The object reports Re λ = −σ for λ ↦ −2σ − conj(λ), and fences the smaller linear-F1
    /// fixed-point subset λ = −σ.</summary>
    private static IInspectable BuildSelfMirrorRoot(ArgParser p, int N)
    {
        if (N < 1 || N > 7)
            throw new ArgumentException($"--root selfmirror needs N in 1..7 (joint-popcount blocked spectrum); got {N}");
        double j = p.OptionalDouble("J") ?? 1.0;
        double gamma = p.OptionalDouble("gamma") ?? 0.1;
        var htype = (p.OptionalString("htype") ?? "XY").ToLowerInvariant() switch
        {
            "heisenberg" or "heis" => HamiltonianType.Heisenberg,
            _ => HamiltonianType.XY,
        };
        var topo = (p.OptionalString("topology") ?? "chain").ToLowerInvariant() switch
        {
            "star" => TopologyKind.Star,
            "ring" => TopologyKind.Ring,
            _ => TopologyKind.Chain,
        };
        var hamiltonian = new ChainSystem(N, j, gamma, htype, topo).BuildHamiltonian();
        var channels = Enumerable.Range(0, N).Select(l => new ChannelRate($"q{l}", gamma)).ToList();
        return new SelfMirrorObject(new MirrorSystem(N, hamiltonian, channels));   // the object inherits the system
    }

    /// <summary>The single-excitation population flow GameObject: an excitation evolved across a Q-grid, with
    /// per-site occupation ⟨n_site⟩(τ) relaxing to 1/N. Args: <c>--N 1..6</c>,
    /// <c>--q-list 1,2,3,5</c> (canonical Q, the grid of <c>simulations/post_ep_dynamics_4d.py</c>), <c>--t-max 6.0</c>, <c>--t-points 60</c>.
    /// Pair with <c>--draw</c> to plot the trajectory curves.</summary>
    private static IInspectable BuildFlowRoot(ArgParser p, int N)
    {
        string qListStr = p.OptionalString("q-list") ?? "1,2,3,5";
        var qGrid = qListStr.Split(',')
            .Select(s => double.Parse(s.Trim(), CultureInfo.InvariantCulture)).ToArray();
        double tMax = p.OptionalDouble("t-max") ?? 6.0;
        int tPoints = p.OptionalDouble("t-points") is { } np ? (int)np : 60;
        var tauGrid = new double[tPoints];
        for (int i = 0; i < tPoints; i++) tauGrid[i] = tMax * i / (tPoints - 1);

        double[]? profile = null;
        string? profileStr = p.OptionalString("gamma-profile");
        if (profileStr is not null)
        {
            profile = profileStr.Split(',')
                .Select(s => double.Parse(s.Trim(), CultureInfo.InvariantCulture)).ToArray();
            if (p.HasFlag("fix-total"))
                profile = PostEpFlowField.NormalizeToTotal(profile, N);
        }
        return new PostEpFlowField(N, qGrid, tauGrid, profile);
    }

    /// <summary>The in-between navigator (the Object Manager telescope): sweeps a dimension's
    /// parameter and reads the marks against the in-between. Six axes:
    /// <c>--axis crossover</c> (default; sweeps the bond angle θ, frozen marks + pure rotation),
    /// <c>--axis jdefect</c> (sweeps a single bond's δJ, palindrome held, eigenvalues shifting and
    /// eigenvectors mixing; extra args <c>--defect-bond</c> default 0, <c>--delta-j-max</c> default 0.1),
    /// <c>--axis interior</c> (the ¼-to-½ interior read as a horizon: the heading θ → 0 from the
    /// interior, the Mandelbrot recursion crawling at the cusp ¼ where time stops, the slowing-is-ours
    /// seam, and the γ-invariant dwell carrying Bell+ through the fold; extra args <c>--eps-lo</c>
    /// default 1e-4, <c>--eps-hi</c> default 0.25, <c>--eps-points</c> default 13, <c>--tol</c> default
    /// 1e-12, <c>--rel-k</c> default 1e-3; N-free, uses <c>--gamma</c> only),
    /// <c>--axis spiral</c> (the interior axis in 2D: the radial readout circle |CΨ|=¼ crossed by every plotted spiral;
    /// only c=+¼ is the period-one cardioid cusp. The crossing angle is the free plotted parameter, the one Kingston steered; extra args
    /// <c>--omega</c> default 0.4, <c>--phi0</c> default 0, <c>--omega-points</c> default 9,
    /// <c>--tmax-factor</c> default 4; N-free, uses <c>--gamma</c> only),
    /// <c>--axis approach</c> (the family of approach shapes: the partial-entanglement start
    /// |ψ(α)⟩=cosα|00⟩+sinα|11⟩ swept over s=sin2α; s is the initial pure-state concurrence,
    /// CΨ(0)=s/3 is one third of it, and a temporal downward crossing occurs iff γ&gt;0 and s&gt;3/4; cubic-term fraction
    /// s²/2 for s&gt;0 (continued as 0 at s=0); Absorption n_diff=2 gives f=e^(−4γt) to every nonzero member, while s=0 is identically zero; extra args <c>--s-lo</c> default 0.3, <c>--s-hi</c>
    /// default 1.0, <c>--s-points</c> default 8, <c>--tmax-factor</c> default 6; N-free, uses
    /// <c>--gamma</c> only),
    /// and <c>--axis ep</c> (the toy 2×2 rate-channel exceptional point: sweeps Q across Q_EP=2/g_eff and
    /// reads the birth of the rotation in the 2-level reduction, the toy's two real decay channels coalescing
    /// defectively at −4γ₀ [the Takt pins], the Rotation angle lifting off [the F95 angle], the toy eigenvector
    /// overlap min(x,1/x)→1 [the toy EP pinch], plus a separately scoped IBM Kingston population handover
    /// plotted in canonical Lindblad Q after conversion from its coherence-rate labels. The defectiveness is the toy reduction's; the
    /// exceptional points of the physical (n,n+1) chain block lie at other Q, see LocalGlobalEpLink / PROOF_F86A section The
    /// real-axis EP. Extra args <c>--g-eff</c> default 4/3, <c>--q-lo</c> default
    /// 0.3, <c>--q-hi</c> default 4, <c>--q-points</c> default 41; N-free, uses <c>--gamma</c> only). Shared args (crossover /
    /// jdefect): <c>--gamma</c>, <c>--theta-points</c>, <c>--slow-count</c>; those two are N capped 1..6
    /// (dense Liouvillian + eigenvectors). Pair with <c>--draw</c> to plot the curves and heatmaps.</summary>
    private static IInspectable BuildBetweenRoot(ArgParser p, int N)
    {
        if (N < 1 || N > 6)
            throw new ArgumentException($"--root between needs N in 1..6 (dense Liouvillian + eigenvectors); got {N}");
        double gamma = p.OptionalDouble("gamma") ?? 0.5;
        int points = p.OptionalDouble("theta-points") is { } tp ? (int)tp : 25;
        int slowCount = p.OptionalDouble("slow-count") is { } sc ? (int)sc : 16;
        string axisName = (p.OptionalString("axis") ?? "crossover").ToLowerInvariant();

        if (axisName == "jdefect")
        {
            int defectBond = p.OptionalDouble("defect-bond") is { } db ? (int)db : 0;
            double deltaJMax = p.OptionalDouble("delta-j-max") ?? 0.1;
            return new JDefectField(N, gamma, defectBond, deltaJMax, points, slowCount);
        }

        if (axisName == "interior")
        {
            double epsLo = p.OptionalDouble("eps-lo") ?? InteriorHorizonField.DefaultEpsLo;
            double epsHi = p.OptionalDouble("eps-hi") ?? InteriorHorizonField.DefaultEpsHi;
            int epsPoints = p.OptionalDouble("eps-points") is { } ep ? (int)ep : 13;
            double tol = p.OptionalDouble("tol") ?? 1e-12;
            double relK = p.OptionalDouble("rel-k") ?? 1e-3;
            return new InteriorHorizonField(epsLo, epsHi, epsPoints, tol, relK, gamma);
        }

        if (axisName == "spiral")
        {
            double omega = p.OptionalDouble("omega") ?? 0.4;
            double phi0 = p.OptionalDouble("phi0") ?? 0.0;
            int omegaPoints = p.OptionalDouble("omega-points") is { } op ? (int)op : 9;
            double tMaxFactor = p.OptionalDouble("tmax-factor") ?? 4.0;
            return new ComplexCuspSpiralField(gamma, omega, phi0, omegaPoints, tMaxFactor);
        }

        if (axisName == "approach")
        {
            double sLo = p.OptionalDouble("s-lo") ?? 0.3;
            double sHi = p.OptionalDouble("s-hi") ?? 1.0;
            int sPoints = p.OptionalDouble("s-points") is { } sp ? (int)sp : 8;
            double tMaxFactor = p.OptionalDouble("tmax-factor") ?? 6.0;
            return new ApproachFamilyField(gamma, sLo, sHi, sPoints, tMaxFactor);
        }

        if (axisName == "ep")
        {
            double gEff = p.OptionalDouble("g-eff") ?? 4.0 / 3.0;
            double qLo = p.OptionalDouble("q-lo") ?? 0.3;
            double qHi = p.OptionalDouble("q-hi") ?? 4.0;
            int qPoints = p.OptionalDouble("q-points") is { } qp ? (int)qp : 41;
            return new EpField(gamma, gEff, qLo, qHi, qPoints);
        }

        DimensionAxis axis = axisName switch
        {
            "crossover" => DimensionAxis.Crossover(N, gamma, points),
            _ => throw new ArgumentException($"unknown axis: {axisName}; known: crossover, jdefect, interior, spiral, approach, ep"),
        };
        return new DimensionField(axis, slowCount);
    }

    /// <summary>The F157 live lab: builds a <see cref="SeatCutBlindnessWitness"/> that rebuilds the
    /// integer single-excitation matrix at inspect time and recomputes the blind count from GF(p)
    /// Krylov ranks at two primes (an upper bound on rational blindness), the span as a second
    /// elimination on the masked commutator.
    /// Args: <c>--N</c> (sites, default 7), <c>--chain xy</c> (the book, default Heisenberg),
    /// <c>--bonds</c> (a comma-separated integer profile of N−1 couplings, zeros permitted, default
    /// uniform 1). The count is guarded at N ≤ 200 and the span at N ≤ 12, both cost and not
    /// physics.</summary>
    private static IInspectable BuildBlindSeatRoot(ArgParser p, int n)
    {
        var book = string.Equals(p.OptionalString("chain"), "xy", StringComparison.OrdinalIgnoreCase)
            ? SeatCutBook.Xy
            : SeatCutBook.Heisenberg;
        long[]? bonds = null;
        if (p.OptionalString("bonds") is { } spec)
        {
            var parts = spec.Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries);
            bonds = new long[parts.Length];
            for (int i = 0; i < parts.Length; i++)
                if (!long.TryParse(parts[i], NumberStyles.Integer, CultureInfo.InvariantCulture, out bonds[i]))
                    throw new ArgumentException(
                        $"--bonds takes integer couplings; could not parse '{parts[i]}'. The exact route has no " +
                        "image for a non-integer J, and the commutant is scale-invariant, so clear denominators " +
                        "instead: [1, 2, 3] and [0.1, 0.2, 0.3] give the same answer.");
        }
        return new SeatCutBlindnessWitness(n, book, bonds);
    }

    private static IInspectable BuildLocalityRoot(ArgParser p, int n)
    {
        static long Integer(ArgParser parser, string key, long fallback)
        {
            var text = parser.OptionalString(key);
            if (text is null) return fallback;
            if (!long.TryParse(text.Trim(), System.Globalization.NumberStyles.Integer, System.Globalization.CultureInfo.InvariantCulture, out long v))
                throw new ArgumentException($"--{key} takes an integer (the witness works in integer rates and couplings); got '{text}'");
            return v;
        }
        static long[]? Rates(string? text, string key) => text?.Split(',').Select(t =>
            long.TryParse(t.Trim(), System.Globalization.NumberStyles.Integer, System.Globalization.CultureInfo.InvariantCulture, out long v)
                ? v : throw new ArgumentException($"--{key} takes integer rates, one per site, comma-separated; got '{text}'")).ToArray();
        var down = Rates(p.OptionalString("down"), "down");
        var up = Rates(p.OptionalString("up"), "up");
        return new MirrorLocalityBoundWitness(n, down, up, Integer(p, "J", 1), Integer(p, "delta", 0), (int)Integer(p, "cut", 1));
    }

    /// <summary>The F121 live lab: builds a <see cref="QuditPartialPalindromeWitness"/> that
    /// materialises the qudit full-Cartan dephasing dissipator at inspect time and recomputes
    /// the partial-palindrome ceiling, the product cap, and the non-product remainder from the
    /// live spectrum. Args: <c>--qudit-d</c> (local dimension, default 3), <c>--qudit-n</c>
    /// (sites, default 2), <c>--gamma</c> (default 0.05). Guarded at d^(2N) ≤ 1024 so
    /// (3,2)=81, (4,2)=256, (3,3)=729 are admitted and (4,3)=4096 is not. Pair with
    /// <c>--draw</c> to plot the live spectrum.</summary>
    private static IInspectable BuildQuditRoot(ArgParser p)
    {
        int d = p.OptionalDouble("qudit-d") is { } dv ? (int)dv : 3;
        int n = p.OptionalDouble("qudit-n") is { } nv ? (int)nv : 2;
        double gamma = p.OptionalDouble("gamma") ?? 0.05;
        return new QuditPartialPalindromeWitness(d, n, gamma);
    }

    /// <summary>The one-ratio chain of PROOF_ONE_RATIO_STEADY_CURRENT.md, exact. Args: <c>--N</c> (default 4),
    /// <c>--drive R|B</c>, and the fractions <c>--tau</c>, <c>--J</c>, <c>--rate</c> written p/q.</summary>
    private static IInspectable BuildOneRatioRoot(ArgParser p, int n)
    {
        var drive = (p.OptionalString("drive") ?? "R").Trim().ToUpperInvariant() switch
        {
            "R" => OneRatioSteadyCurrentWitness.DriveKind.ReturnJump,
            "B" => OneRatioSteadyCurrentWitness.DriveKind.TwoBaths,
            var other => throw new ArgumentException($"--drive must be R or B; got '{other}'"),
        };
        RCPsiSquared.Core.Numerics.BigRational? Fraction(string key)
        {
            if (p.OptionalString(key) is { } text) return OneRatioSteadyCurrentWitness.ParseRational(text);
            if (p.HasFlag(key)) throw new ArgumentException($"--{key} needs a value written p/q");
            return null;
        }
        return new OneRatioSteadyCurrentWitness(n, drive, Fraction("tau"), Fraction("J"), gamma: null, Fraction("rate"));
    }

    /// <summary>The eigenVECTOR holonomy around the (1,2)-block defective seed (i⁴=1 memory loop): encircle
    /// the EP q* in the complex plane and recompute the frame-monodromy of the two coalescing eigenvectors
    /// in the biorthogonal vᵀv gauge. Arg: <c>--N</c> (default 5; the full 50-dim block tracks cleanly).
    /// <c>--N 9</c> = the living seed studied 2026-07-07 (the full block leaks on odd loops — the per-loop
    /// span residual makes it visible). Pair with <c>--draw</c> to plot the span residual per loop.</summary>
    private static IInspectable BuildHolonomyRoot(ArgParser p)
    {
        int n = p.OptionalDouble("N") is { } nv ? (int)nv : 5;
        return new SeedHolonomyWitness(n);
    }

    /// <summary>The zoom-out, the Symphony: one open quantum system, one time evolution, every lens on a
    /// shared timeline, plus the cross-lens events axis. Args (honored like <c>mirror</c>):
    /// <c>--N 2..5</c> (default 3), <c>--J</c> (default 1), <c>--gamma</c> (default 0.1),
    /// <c>--htype XY|Heisenberg</c>, <c>--topology chain|star|ring</c>, <c>--initial bell|excitation|bonding</c>
    /// (default bell), <c>--t-max</c> (default 1/γ), <c>--t-points</c> (default 60). Pair with
    /// <c>--draw</c> to plot the CΨ, K, and light curves.
    ///
    /// <para>The painters' movement (PTF): pass <c>--defect-bond &lt;int&gt;</c> (and optionally
    /// <c>--delta-j</c>, default 0.02) to grow the "movement: painters" child — the piece played a
    /// second (defected) and a guard third (δJ/2) time, the per-site α_i field, the closure Σ ln α,
    /// and the live K₁ chiral mirror. Canonical to the XY chain with a real initial state; declines
    /// honestly otherwise.</para>
    /// <para>The seam movement (movement 4, the calibration topology): pass <c>--calibrate</c> (and
    /// optionally <c>--lab-unit &lt;name&gt;</c>, default "model-unit") to grow "movement: the seam" —
    /// the γ-anchor (γ₀ = gap/2) and J-anchor (J from the coherence hand) recover (γ₀, J), and the
    /// over-determination gate certifies they reconcile through Q (firing outside the XY, Q ≥ Q*(N)
    /// domain). Spectrum-only; the converse of the clock movement (--tempo-ratio).</para></summary>
    private static IInspectable BuildSymphonyRoot(ArgParser p, int N)
    {
        if (N < 2 || N > Symphony.MaxN)
            throw new ArgumentException($"--root symphony needs N in 2..{Symphony.MaxN} (dense d²×d² Liouvillian); got {N}");
        double j = p.OptionalDouble("J") ?? 1.0;
        double gamma = p.OptionalDouble("gamma") ?? 0.1;
        var htype = (p.OptionalString("htype") ?? "XY").ToLowerInvariant() switch
        {
            "heisenberg" or "heis" => HamiltonianType.Heisenberg,
            _ => HamiltonianType.XY,
        };
        var topo = (p.OptionalString("topology") ?? "chain").ToLowerInvariant() switch
        {
            "star" => TopologyKind.Star,
            "ring" => TopologyKind.Ring,
            _ => TopologyKind.Chain,
        };
        var initial = (p.OptionalString("initial") ?? "bell").ToLowerInvariant() switch
        {
            "excitation" or "single" or "se" => InitialStateKind.SingleExcitation,
            "bonding" or "sine" => InitialStateKind.BondingMode,
            _ => InitialStateKind.BellPair,
        };
        double tMax = p.OptionalDouble("t-max") ?? double.NaN;
        int tPoints = p.OptionalDouble("t-points") is { } np ? (int)np : 60;
        int? defectBond = p.OptionalDouble("defect-bond") is { } db ? (int)db : null;
        double deltaJ = p.OptionalDouble("delta-j") ?? 0.02;
        double? tempoRatio = p.OptionalDouble("tempo-ratio");
        bool calibrate = p.HasFlag("calibrate");
        string? labUnit = p.OptionalString("lab-unit");
        var sym = new Symphony(N, j, gamma, htype, topo, initial, tMax, tPoints, defectBond, deltaJ,
            carrierPair: null, tempoRatio: tempoRatio, calibrate: calibrate, labUnit: labUnit);
        if (p.HasFlag("export"))
            ExportSymphonyCsv(sym, p.OptionalString("export-name"));
        return sym;
    }

    /// <summary>Writes the Symphony's already-computed reel to CSV for an external plotter (--export):
    /// the Liouvillian spectrum (every mode's whole life as one point λ) and the film curves (global CΨ,
    /// local CΨ, light over the shared timeline). Lets simulations/reel_and_projector.py draw the
    /// "with t-axis" film and the "without t-axis" time-erased spectrum from the LIVE LAB, not the
    /// deprecated Python framework. I/O lives here in the Cli layer; the Symphony witness stays pure.</summary>
    private static void ExportSymphonyCsv(Symphony s, string? exportName = null)
    {
        string baseDir = Path.Combine(RepoRootLocator.Require(), "simulations", "results", "symphony_reel");
        string dir = exportName is { Length: > 0 } ? Path.Combine(baseDir, exportName) : baseDir;
        Directory.CreateDirectory(dir);
        var inv = CultureInfo.InvariantCulture;
        double sigma = s.N * s.Gamma;

        var ev = new StringBuilder();
        ev.AppendLine($"# N={s.N} J={s.J.ToString("R", inv)} gamma={s.Gamma.ToString("R", inv)} "
            + $"Q={(s.J / s.Gamma).ToString("R", inv)} sigma={sigma.ToString("R", inv)} "
            + $"center={(-sigma).ToString("R", inv)}");
        ev.AppendLine("Re,Im");
        foreach (var lam in s.LiouvillianEigenvalues)
            ev.AppendLine($"{lam.Real.ToString("R", inv)},{lam.Imaginary.ToString("R", inv)}");
        File.WriteAllText(Path.Combine(dir, "symphony_eigenvalues.csv"), ev.ToString());

        var cu = new StringBuilder();
        cu.AppendLine("t,K,global_CPsi,local_CPsi,light");
        var t = s.TimeGrid;
        var st = s.States;
        for (int i = 0; i < t.Count; i++)
            cu.AppendLine(
                $"{t[i].ToString("R", inv)},{(s.Gamma * t[i]).ToString("R", inv)},"
                + $"{Symphony.Cpsi(st[i]).ToString("R", inv)},{s.LocalCpsi(st[i]).ToString("R", inv)},"
                + $"{Symphony.LightContent(st[i]).ToString("R", inv)}");
        File.WriteAllText(Path.Combine(dir, "symphony_curves.csv"), cu.ToString());

        System.Console.WriteLine($"[export] symphony reel written to {dir}");
        System.Console.WriteLine($"[export]   symphony_eigenvalues.csv  ({s.LiouvillianEigenvalues.Count} modes)");
        System.Console.WriteLine($"[export]   symphony_curves.csv       ({t.Count} time points)");
    }

    /// <summary>The F116 live lab: builds a <see cref="GoldenRouterWitness"/> that re-runs the soft-certifier
    /// router machinery at inspect time, watches the §7.12 ceiling close on the Z-middle cases (the 2 → 0
    /// step, the window-summed golden router), and root-finds the metallic frame ratio r(c) from the router
    /// itself, comparing it against the closed-form metallic mean. Args: <c>--router-c</c> (comma-separated
    /// weights, default 0,1,2,3). Pair with <c>--draw</c> to plot the residual ‖{W, S}‖_F over r at c = 1
    /// (dipping to zero at φ).</summary>
    private static IInspectable BuildRouterRoot(ArgParser p)
    {
        IReadOnlyList<double>? weights = null;
        if (p.OptionalString("router-c") is { } raw)
        {
            var parsed = raw.Split(',', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries)
                .Select(s => double.Parse(s, System.Globalization.CultureInfo.InvariantCulture))
                .ToList();
            if (parsed.Count > 0) weights = parsed;
        }
        return new GoldenRouterWitness(weights);
    }

    private static CoherenceBlock BuildCoherenceBlock(ArgParser p, int N)
    {
        int n = p.RequireInt("n");
        double gamma = p.RequireDouble("gamma");
        return new CoherenceBlock(N, n, gamma);
    }

    /// <summary>Returns an explicit Q-grid only when the caller passed at least one of
    /// <c>--q-lo</c>, <c>--q-hi</c>, <c>--q-grid-points</c>; otherwise null lets the underlying
    /// primitive use its own canonical default. At N≥9 the default upper bound 4.0 clips
    /// flanking-Interior peaks (Q_peak sticks at the edge) — pass <c>--q-hi 6.0</c> or higher.
    /// </summary>
    private static IReadOnlyList<double>? BuildOptionalQGrid(ArgParser p, int? qGridPoints)
    {
        double? lo = p.OptionalDouble("q-lo");
        double? hi = p.OptionalDouble("q-hi");
        if (lo is null && hi is null && qGridPoints is null) return null;
        double gridLo = lo ?? 0.20;
        double gridHi = hi ?? 4.00;
        int gridPoints = qGridPoints ?? 153;
        return ResonanceScan.LinearQGrid(gridLo, gridHi, gridPoints);
    }

    /// <summary>Builds <see cref="BlockCpsiTrajectory"/> at the given <c>--Q</c> across a
    /// time grid spanning [0, <c>--t-max</c>] with <c>--t-points</c> samples (defaults
    /// t_max = 4·t_peak = 1/γ₀, t-points = 41). The trajectory tests Question B from
    /// the 2026-05-07 open-questions memory: does CΨ_block cross 1/4 under L_block(Q)
    /// evolution from the maximally-coherent initial state?</summary>
    private static IInspectable BuildC2CpsiRoot(CoherenceBlock block, ArgParser p)
    {
        double q = p.OptionalDouble("Q") ?? 1.0;
        double tMax = p.OptionalDouble("t-max") ?? (1.0 / block.GammaZero);
        int tPoints = p.OptionalDouble("t-points") is { } np ? (int)np : 41;
        var timeGrid = new double[tPoints];
        for (int i = 0; i < tPoints; i++) timeGrid[i] = tMax * i / (tPoints - 1);
        return BlockCpsiTrajectory.Build(block, q, timeGrid);
    }

    /// <summary>Builds <see cref="C2BlockCpsiQScan"/> with single-bond perturbation across
    /// a Q range. Args: <c>--bond N</c> (perturbed bond index, 0..NumBonds-1),
    /// <c>--delta D</c> (perturbation magnitude in units of γ₀, default 0.5),
    /// <c>--snap-t T</c> (snapshot time, default t_peak = 1/(4γ₀)),
    /// <c>--q-lo</c>, <c>--q-hi</c>, <c>--q-grid-points</c> (defaults 0.2, 3.0, 29).</summary>
    private static IInspectable BuildC2CpsiScanRoot(CoherenceBlock block, ArgParser p)
    {
        int bond = p.OptionalDouble("bond") is { } b ? (int)b : 0;
        double deltaUnits = p.OptionalDouble("delta") ?? 0.5;
        double delta = deltaUnits * block.GammaZero;
        double snapT = p.OptionalDouble("snap-t") ?? (1.0 / (4.0 * block.GammaZero));
        double qLo = p.OptionalDouble("q-lo") ?? 0.2;
        double qHi = p.OptionalDouble("q-hi") ?? 3.0;
        int qPoints = p.OptionalDouble("q-grid-points") is { } np ? (int)np : 29;
        var qGrid = ResonanceScan.LinearQGrid(qLo, qHi, qPoints);
        return C2BlockCpsiQScan.Build(block, bond, delta, snapT, qGrid);
    }

    private static IInspectable BuildF86Root(CoherenceBlock block, bool withMeasured, int? qGridPoints)
    {
        var kb = new F86KnowledgeBase(block);
        if (!withMeasured) return kb;

        double[] qGrid = qGridPoints is { } np ? ResonanceScan.LinearQGrid(0.20, 4.00, np) : ResonanceScan.DefaultQGrid();
        var measuredCurve = new ResonanceScan(block).ComputeKCurve(qGrid);
        var matches = kb.CompareTo(measuredCurve);
        return new InspectableNode(
            displayName: kb.DisplayName + " + measured comparison",
            summary: $"{kb.Summary}; scan over {qGrid.Length} Q points",
            children: new IInspectable[]
            {
                kb,
                InspectableNode.Group("measured vs predicted",
                    matches.Cast<IInspectable>().ToArray()),
            });
    }

    private static IInspectable BuildFourModeRoot(CoherenceBlock block, bool withQSweep, int? qGridPoints)
    {
        if (block.C < 2)
            throw new InvalidOperationException(
                $"--root fourmode requires chromaticity ≥ 2; got c={block.C} for N={block.N}, n={block.LowerPopcount}.");
        var eff = FourModeEffective.Build(block);
        if (!withQSweep) return eff;

        double[] qGrid = qGridPoints is { } np ? ResonanceScan.LinearQGrid(0.20, 4.00, np) : ResonanceScan.DefaultQGrid();
        var sweep = new LEffSweepView(eff, qGrid);
        return new InspectableNode(
            displayName: $"FourModeEffective+QSweep (c={block.C}, N={block.N}, n={block.LowerPopcount}, γ₀={block.GammaZero:G3})",
            summary: $"4-mode block + L_eff sweep over {qGrid.Length} Q points",
            children: new IInspectable[] { eff, sweep });
    }

    private static int RunClaim(ArgParser p, string claimName)
    {
        int maxDepth = (int)(p.OptionalDouble("max-depth") ?? 4);
        string? exportJson = p.OptionalString("export-json");
        var registry = KnowledgeRegistryFactory.BuildDefault();
        var claim = registry.All().FirstOrDefault(c => c.GetType().Name == claimName);
        if (claim is null)
        {
            Console.Error.WriteLine($"error: no registered claim with type name '{claimName}'");
            return 1;
        }

        bool wroteSomething = false;
        if (exportJson is not null)
        {
            InspectionJsonExporter.WriteToFile(claim, exportJson);
            Console.Error.WriteLine($"# wrote JSON to {exportJson}");
            wroteSomething = true;
        }
        bool jsonOnly = p.HasFlag("json-only");
        if (!jsonOnly)
        {
            Console.WriteLine(ConsoleTreeRenderer.Render(claim, maxDepth, drawPayloads: p.HasFlag("draw")));
            wroteSomething = true;
        }
        return wroteSomething ? 0 : 2;
    }

    /// <summary>The single source of truth for inspect roots: name, one-line description, the
    /// factory that builds the <see cref="IInspectable"/> from a parsed context, and the default
    /// <c>--max-depth</c> for a bare render. The <c>Run</c> switch is a lookup into this list;
    /// the world root walks it. F86 keeps default depth 1 because its full knowledge base,
    /// expanded at depth ≥ 2, triggers <see cref="Resonance.WitnessCache"/>-backed full-block
    /// scans across the entire (c, N) anchor grid — OOM-prone on workstation memory. The world
    /// root keeps default depth 2 so a bare <c>--root world</c> never enumerates a catalog node's
    /// children (and so never fires any heavy factory). Pass <c>--max-depth N</c> for deeper.
    /// </summary>
    public static readonly IReadOnlyList<RootCatalogEntry> Catalog = new RootCatalogEntry[]
    {
        new("fourmode", "the live 4-mode effective block (default root)",
            c => BuildFourModeRoot(BuildCoherenceBlock(c.Parser, c.N), c.WithQSweep, c.QGridPoints)),
        new("f86", "F86 universal-shape knowledge base (Q-peak, t-peak, EP)",
            c => BuildF86Root(BuildCoherenceBlock(c.Parser, c.N), c.WithMeasured, c.QGridPoints),
            DefaultDepth: 1),
        new("c2hwhm", "C₂ HWHM-ratio across a Q-grid",
            c => C2HwhmRatio.Build(BuildCoherenceBlock(c.Parser, c.N), BuildOptionalQGrid(c.Parser, c.QGridPoints))),
        new("c2cpsi", "block CΨ trajectory through the ¼ cusp under L_block(Q)",
            c => BuildC2CpsiRoot(BuildCoherenceBlock(c.Parser, c.N), c.Parser)),
        new("c2cpsi-scan", "block CΨ Q-scan with a single-bond perturbation",
            c => BuildC2CpsiScanRoot(BuildCoherenceBlock(c.Parser, c.N), c.Parser)),
        new("f71", "F71 chain-mirror knowledge base",
            c => new F71KnowledgeBase(c.N)),
        new("f1", "F1 palindrome knowledge base",
            c => BuildF1Root(c.Parser, c.N)),
        new("time-exclusion", "TIME_IRREVERSIBILITY_EXCLUSION, the typed argument behind F49's cross-term value: the anticommutator {L_H, L_Dc} of the Hamiltonian and F1-centered dephasing Liouvillians, with one rate on all sites, vanishes ONLY at N=2 (the Pythagorean split L_c²=L_H²+L_Dc²), its size over the two norms being R(N)=√((N−2)/(N·4^(N−1))); but the COMMUTATOR [L_H, L_Dc] ≠ 0 already at N=2, so the vanishing is NOT a separability/reversibility criterion — the naive arrow-of-time reading is EXCLUDED. Builds both norms across N via LindbladianBuilder and cross-checks the anticommutator against the F49 closed form fed a live per-bond norm (two computations meeting). --N sweeps up to that N (≤5)",
            c => new TimeIrreversibilityExclusionWitness(
                c.Parser.HasFlag("N") ? c.N : 4,
                c.Parser.OptionalDouble("gamma") ?? 0.05,
                c.Parser.OptionalDouble("J") ?? 1.0),
            RequiresN: false, HonorsOptionalN: true),
        new("quarter-uniqueness", "UNIQUENESS_PROOF, the typed argument behind the chosen ¼ normal form. Within the assumed normalized recurrence/power family, purity motivates α=2 but does not derive the recurrence; physical selection remains open. In that family the fold threshold CΨ*_α=(α−1)^(α−1)/(α^α·Ψ^(α−2)) is state-independent only at α=2, where the Ψ^(α−2) factor drops out and it equals ¼, and the α=2 fixed-point discriminant D=1−4CΨ has its zero at ¼. Sweeps α at two probe states (spread=0 only at α=2) + the discriminant across CΨ; elementary arithmetic, exact. --psi-low / --psi-high set the probe states",
            c => new QuarterBoundaryUniquenessWitness(
                c.Parser.OptionalDouble("psi-low") ?? 0.3,
                c.Parser.OptionalDouble("psi-high") ?? 0.7),
            RequiresN: false),
        new("noise-origin", "INCOMPLETENESS_PROOF, the noise-origin candidates and what each is worth: none of the five rules out an internal origin, so the origin is OPEN. What is exact is the trace identity, a palindrome centred away from zero certifies a non-unitary generator, i.e. OPEN rather than EXTERNAL. Candidate 5 (the dimension algebra d²−2d=0 ⟹ d∈{0,2}, d=1 and d≥3 excluded) is recomputed live; candidate 1 is the typed F63 [Π²,L]=0, a symmetry of the dephasing; candidates 2-4 (single-qubit decay, now open; the bath of qubits, which can carry the noise and leaves its supply open; d=0's property-lessness) are surfaced from the proof, the heavier process-tomography compute of candidate 2 deferred. --max-d sets the dimension sweep",
            c => new NoiseOriginExclusionWitness(
                c.Parser.OptionalDouble("max-d") is { } m ? (int)m : NoiseOriginExclusionWitness.DefaultMaxD),
            RequiresN: false),
        new("n5diabolic", "F164, the N=5 real-q A₂ locus: these are the only real-q points in the N=5/N=6 A2 inventories. q is the settable parameter and lambda is the resulting spectral eigenvalue, not a second control (q = ±1.1292509708747671, λ = −4.7919603651796410). The double eigenvalue is SEMISIMPLE by Galois conjugacy rather than a contour reading. Current N=5 truth: 24 imaginary-q loci are directly Hermitian-certified; F164 certifies the complete 26-member R-odd orbit, overlapping 12 Hermitian loci and adding 2 real-q plus 12 nonreal-q loci. Thus 38 distinct loci are exact-certified and only 20 nonreal-q R-even loci remain numerical-only; the classifier still reads all 32 nonreal-q loci. An empty exactRankCertificates array is classifier-local provenance. At N=6 all 266 exact rational tBox.real intervals exclude zero, rather than a display midpoint deciding the axis. Recomputes the sector split 50 = 26 + 24, the coupling book pinned by spectrum/operator reconstruction, the real-symmetry residual, the nullity-2 reading, and the direction law: RVR=-V implies P_- V P_-=0 independent of the base point; reflection symmetry of the base is needed only for invariant subspaces. This is not an all-N theorem and no metrological claim follows. The irreducibility of A₂_O is consumed from simulations/o2b_gcd_certificate.py, not redone here",
            c => new RouteBN5RealQSemisimpleWitness(),
            RequiresN: false),
        new("n6unfolding", "F163: N=6, 266 complex-q A2 loci and local end-bond epsilon/epsilon/epsilon^2 unfolding. " +
            "Rebuilds the exact 90=45+45 pencil, joins the certified inventory, and recomputes the mod367 cycle and mod101 effective matrices. " +
            "The complete bounded-CRT factorization is consumed certificate input; complex parameter geometry, not an all-N or physical measurement claim",
            c => new RouteBN6A2UnfoldingWitness(), DefaultDepth: 2, RequiresN: false),
        new("f87", "F87 trichotomy knowledge base",
            c => BuildF87Root(c.Parser, c.N)),
        new("pi2", "Π² polarity knowledge base",
            c => BuildPi2Root(c.Parser, c.N)),
        new("mirror", "the live MirrorSystem (slow modes, palindrome, the clock's two hands)",
            c => BuildMirrorRoot(c.Parser, c.N)),
        new("symphony", "the zoom-out: one system, one evolution, every lens on a shared timeline",
            c => BuildSymphonyRoot(c.Parser, c.N)),
        new("envelope", "finite CΨ rise atlas: named global/local N-Q-K windows, reporting bar and refinement controls; no theorem or absence verdict from samples",
            c => new EnvelopeTheoremWitness(c.N)),
        new("clock", "the two clocks: the γ-protected band-edge ladder (N≥3) and the γ-pulled exceptional point (N=2)",
            c => new ClockHandLadderWitness(
                c.Parser.OptionalDouble("J") ?? ClockHandLadderWitness.DefaultJ,
                c.Parser.OptionalDouble("gamma") ?? ClockHandLadderWitness.DefaultGamma),
            RequiresN: false),
        new("bandedge", "the topology-general band edge = J × adjacency spectral radius; the law + the gap-dominance map (chain/star/ring)",
            c => new TopologyBandEdgeWitness(
                c.Parser.OptionalDouble("J") ?? TopologyBandEdgeWitness.DefaultJ,
                c.Parser.OptionalDouble("gamma") ?? TopologyBandEdgeWitness.DefaultGamma),
            RequiresN: false),
        new("ceiling", "the structural ceiling closed forms: g2(K_N)=4/N, g2(star_N)=4/(N−1), the N=4 (2,2) outlier 2−2/√3, from the commutant rep structure",
            _ => new StructuralCeilingWitness(), RequiresN: false),
        new("protection", "the qudit mirror-protection scaling law: the per-site product mirror protects P(d, N) / d^{2N} = (2/d)^N of the coherence space for d ≤ 5, falling as the N-th power of 2/d; = 1 ⟺ d=2 (the qubit is the unique full-mirror dimension); from d = 6 the cap exceeds (2d)^N (180 > 144 at N = 2). Rates stay d-independent.",
            _ => new QuditMirrorProtectionWitness(), RequiresN: false),
        new("horizon", "the coherence horizon Q*(N): the single-excitation EP, and the handover Q_h below it where the full Liouvillian's slowest mode stops oscillating (one event at N=2,3, two from N=4)",
            _ => new CoherenceHorizonWitness(), RequiresN: false),
        new("missingphase", "the onsets of THE_MOTION_AND_THE_MISSING_PHASE §8, recomputed in exact ℚ(i): one end bond detuned and the light on the centre seat, the three readings starting at t^(m+1), t^(m+1 or m+2) and ±t^(2m+1), each against the page's closed form. Carries §9's exact checks at N = 5..13, and gates the §8.1 reduction against the full Lindbladian at N = 5",
            _ => new MissingPhaseOnsetWitness(), RequiresN: false),
        new("missingphasescale", "fixed N=7 live spectral/geometry companion to PROOF_MISSING_PHASE_RELAXATION_SCALE: the A/(1,1) rank-two clusters are independently read from A and A†, while a separate 7x7 Hilbert route reads the centre-light germ and five non-I_E Kato coefficients. This is not the short-time onset, not an all-N theorem, not the full Liouvillian gap, and not an observable lifetime",
            c => new MissingPhaseRelaxationScaleWitness(
                c.Parser.OptionalDouble("epsilon") ?? MissingPhaseRelaxationScaleWitness.DefaultEpsilon,
                c.Parser.OptionalDouble("gamma") ?? MissingPhaseRelaxationScaleWitness.DefaultGamma),
            RequiresN: false),
        new("missingphasereadout", "fixed N=7 exact physical slow readout: complete uniform rank-two residue (exact ranks, left = right eigenoperators), ZZ/XX endpoints, physical pair maps with their null tiers (seven pairs at epsilon=0, three at first order), decoder quadratures, the Z-tagged three-site current that reads what every pair loses, and the leakage derivative at rational gamma=3/10. Local coupling, not a d_out/d_2 lifetime",
            _ => new MissingPhaseSlowReadoutWitness(), RequiresN: false),
        new("epcharacter", "the artifact-free EP-character diagnostic (Riesz ‖P‖ / departure-from-normality / geo-vs-alg): the non-eig sibling of PhaseRigidity that shows the coherence-horizon √-EP to be DEFECTIVE (a Jordan block: as Q → Q* the pair's split closes while its departure stays near 4), not a diabolic degeneracy. Gate-first (toy Jordan→DEFECTIVE, diag→DIABOLIC); the eig phase rigidity, small beside an exceptional point too, corroborates it and does not certify it",
            _ => new EpCharacterWitness(), RequiresN: false),
        new("f89octic", "the F89 path-3 octic EP-character (live EpCharacter): DIABOLIC (semisimple — eigenvalues coalesce, eigenvectors independent; geo=alg=2, dep≈0), NOT a defective EP. The exact double discriminant factor locates an analytic crossing after pair isolation; character comes from the twin-scalar restriction and live diagnostics, not from even order alone. The diabolic sibling of the coherence-horizon defective √-EP (--root epcharacter)",
            _ => new F89OcticCharacterWitness(), RequiresN: false),
        new("crosstriple", "the F127/F128/F129/F130/F133/F134/F139 family, live: the F127 GF(p) variety slice + core identity + closed form + sheet lattice, the F128 flip lemma (exact ℤ) + factorization + sharper locus, the F129 exact ℤ[ζ_2n] level-collision census (n ≤ 60) + family-inventory sum tie, the F130 exact collision decoupling (every proof cell + controls), the F133 symplectic closed form of W (sin-s lemma + read-off spot + GF(p) certificate), the F134 two-row reflection law (table + read-off + the l = 2 fence), and the F139 seam identity deriving F134 from F133 (the wall as a Chebyshev divisor: Φ_k = S₁₀·(−1)^k P_k + R_k, deg R_k ≤ 4+k, exact ℤ on an own five-variable engine). Each check carries its own discriminating control; the proof objects stay the 527/527 grid+CRT wall and the committed f12*/f13* gates. Seconds to ~a minute (the F133 halves build), fully deterministic",
            _ => new CrossTripleOrthogonalityWitness(), RequiresN: false),
        new("holonomy", "the eigenVECTOR holonomy around the (1,2)-block defective seed = the mod-4 memory loop i⁴=1: encircling the EP, the coalescing eigenvector frame (transported in the biorthogonal vᵀv gauge) rotates 90°/loop (M₁ eig ±i), M₂=−I, M₄=+I — the operator NinetyDegreeMirrorMemory at the LIVING seed, the eigenVECTOR-phase companion of the eigenVALUE swap (Numerics/Monodromy). Default N=5 (full block clean, ~1s); --N 9 = the 2026-07-07 living seed (~2 min; the witness auto-selects the R=+1 sector, where the full block leaks). Live vᵀv-gauge frame transport",
            c => BuildHolonomyRoot(c.Parser), RequiresN: false, HonorsOptionalN: true),
        new("f89galois", "the F89 path-k H_B-mixed Galois groups (k=3..6): Gal(F_d/Q(i)(q)) = S_d for d=8/18/32/53, NON-SOLVABLE ⟹ the decay rates λ_k(q) have no radical closure in q=J/γ. all four paths fully live (block → Berkowitz over Z[i] → isolate F_d by dividing out the reconstructed AT factor, validation triple → Frobenius ⟹ S_d); the AT factor is rebuilt from the rate-confined invariant subspace, never imported (the committed F_d literals are only a test cross-check). The Galois sibling of the EP-character witness (--root f89octic)",
            _ => new F89PathKGaloisWitness(), RequiresN: false),
        new("topowritability", "topology controls the relaxation's Galois writability: the wiring's automorphism group caps the (SE,DE) factor degrees N-independently when it is large (complete K_N → cap 4, radically writable for all N; star K_{1,N−1} → cap 9, a fixed S_9 scramble) and lets them grow when it is small (ring D_N, chain S_2 → S_8/18/32/53). Live: builds the (SE,DE) block, verifies [L,ρ(g)]=0 for Aut(G), and recomputes the cap = the standard-rep multiplicity via the character sum. The classification sibling of --root f89galois",
            _ => new TopologyGaloisWritabilityWitness(), RequiresN: false),
        new("galoischaos", "Galois vs spectral chaos: does the H_B-mixed half (chain Galois S_8/18/32/53, no radical closure) read as dissipative quantum chaos (GinUE) at fixed q? A clean NULL — it reads Poisson-like/sub-Poisson on the structured Delta=0 XY frequency lattice. This does not classify the Liouvillian as integrable. Algebraic chaos (Galois over the q=J/γ field) ≠ spectral chaos (RMT at fixed q); the former does not imply the latter. Live: the shared (SE,DE) block → MathNet EVD → complex spacing ratio (Sá-Ribeiro-Prosen), whose own GinUE reference confirms it CAN see chaos. The sector-resolved test the global RMT scan left open; the q-parametric monodromy (--root f89octic discriminant/EP loci) is where the Galois structure does live. The spectral-statistics sibling of --root topowritability",
            _ => new GaloisSpectralChaosWitness(), RequiresN: false),
        new("fillcsr", "the F89 Door-C finite-size filling comparison at canonical Delta=1 plus disorder. Nonzero Delta breaks the underlying Hamiltonian's free-fermion additivity, but uniform XXZ remains Bethe-integrable; at Delta=0 the random-field XY Hamiltonian remains quadratic (Anderson/free fermions), which does not classify the Z-dephasing Liouvillian as a quadratic generator; generic random field plus Delta!=0 is the interacting disordered nonintegrable test. These knobs can break reflection/conjugation/cross-fold without each breaking Hamiltonian integrability. The finite executed CSR evidence contrasts dilute (1,2) and dense (wKet,wBra) near N/2 at the same disorder distribution but in separately sampled realization ensembles: dense angular repulsion trends toward GinUE (≈−0.09/−0.13/−0.16 at N=6/7/8 = 43/56/67% of the size-matched GinUE angle), while dilute ⟨cosθ⟩ remains near 0. This is an ensemble comparison, not a within-realization causal intervention or a universal filling/thermalization theorem. GinUE comparison only: unequal weight (p,p+1) and one measured disordered conjugation mismatch do not determine the full sector symmetry algebra or irreducible SRP class, which remain open. Live: general WeightCoherenceBlock + random field → MathNet EVD → complex spacing ratio, pooled per-spectrum with finite-size-matched refs. The kernel retains finite-precision cluster representatives; its counts and CSR are tolerance-dependent and not an exact degeneracy census. The sequel to --root galoischaos",
            _ => new FillingThresholdWitness(), RequiresN: false),
        new("galoismonodromy", "where the F89 octic's Galois structure lives spectrally: the q-parametric MONODROMY (the sequel to the --root galoischaos fixed-q null). As q=J/γ loops the complex plane the 8 octic roots braid, and that braiding IS the Galois group. G2 live: a loop around q_EP≈0.659 returns the identity, corroborating single-valued sheets but not deciding semisimplicity (an analytic defective pair can also have identity eigenvalue monodromy). The simple zeros of P_10 carry transpositions that generate Gal(F_8)=S_8. Built on the trusted 12×12 block + validated tracker",
            _ => new GaloisMonodromyWitness(), RequiresN: false),
        new("branchpalindrome", "the F89 octic branch locus is a palindrome (the typed home F89BranchLocusPalindromeClaim): the EP/diabolic collisions are mirror-symmetric about Re λ = −σ = −4, FORCED by the F1 palindrome carried antiunitarily on the (SE,DE) block (T L(q) T⁻¹ = −L(q̄)−2σ, a same-q fold at real q; all-q holomorphic identity F8(λ,q)=F8(−λ−8,−q); spectral action λ↦−λ̄−2σ). Two-sided gate live: the octic closes under the antiunitary mirror, not the linear one; every EP on the line or in a mirror pair, no orphan. Semisimplicity follows from the twin-scalar restriction at the N=4 point, not the mirror alone: the sampled XXZ Delta control stays on-line yet defects, read live (at Δ = 0.02 the q_EP crossing splits into two Jordan EP2s at real q, both on Re λ = −4, each alg 2, geo 1), a local control and not an all-N cause. The q-direction sibling of --root galoismonodromy; reading reflections/ON_WHO_WATCHES_WHOM.md",
            _ => new BranchLocusPalindromeWitness(), RequiresN: false),
        new("diabolicparity", "the odd-N real-q diabolic onset, grounded from below: the sector-swap. The site reflection R splits the (SE,DE) block into R-even/R-odd; the realness antiunitarity Σ L Σ = L† maps even↔odd at EVEN N, where R turns the sign Σ (σ_even = conj σ_odd EXACTLY, neither sector self-conjugate), and acts within each sector at ODD N, where R keeps it (self-conjugate ⟹ R-even carries real eigenvalues, two of which cross semisimply = the real-q diabolic). Live: builds the full block, splits by R, measures self/cross-conjugacy across N=5..9, and reproduces the C# scout's N=7 (λ=−4.942) and N=9 (λ=−5.424) diabolics in R-even. The from-below grounding of the diabolic_over_higher_n arc; reading experiments/spectral/F89_PATH_K_DIABOLIC.md and SLOW_MODE_R_PARITY.md",
            _ => new DiabolicReflectionParityWitness(), RequiresN: false),
        new("crossfold", "Move 4, answered: the (SE,DE) diabolics PAIR across the (SE,DE)↔(SE,w_{N−2}) cross-block fold, because that fold is an EXACT antiunitary similarity. The branch-locus palindrome's bra bit-flip ρ[a,b]→ρ[a,b̄] (F89c lemma, n_diff(a,b̄)=N−n_diff) maps the (SE,DE)=(w1,w2) block to the (SE,w_{N−2})=(w1,N−2) block; the witness builds both blocks + the bra-complement permutation P and checks L(1,N−2)(q̄) = −P·conj(L(1,2)(q))·Pᵀ − 2N·I to machine zero (N=4..9, every q, every Δ). STRONGER than foldcross's spectrum match: an antiunitary similarity preserves Jordan structure, so a certified coalescence at (q,λ) maps to one at (q̄,−λ̄−2N) with identical gap and character; the character itself comes from XxzCoherenceBlock's certificate, not from a small sampled gap. N=4 is the degenerate partner=self within-block self-fold; for N≥5 the partner is a different block and the N=4 on-line 'zeros' become cross-block mirror partners. Reproduces the N=7 real-q diabolic pairing live (q*=1.1264485133, λ*=−4.9418574904, certified Diabolic 2/2 at Δ=0 ↔ −9.0581425096), and reads an N=7 Δ = 0.02 EP2 and its partner turning defective in lockstep. The Move-4 grounding of the diabolic_over_higher_n arc; reading experiments/spectral/F89_PATH_K_DIABOLIC.md and F89_BRANCH_LOCUS_PALINDROME.md",
            _ => new CrossFoldSimilarityWitness(), RequiresN: false),
        new("gauge", "the BIPARTITE GAUGE and its commutation criterion: why a coherence block's R-sectors are real matrix families on one parity and conjugate-SWAPPED on the other, decided by the single character (p+q)(N−1). 𝒟 = diag((−1)^(σ(a)+σ(b))), σ the sum of OCCUPIED SITE INDICES; writing L(q) = A + q·C with A the real AT diagonal and C the pure-imaginary hopping, a nearest-neighbour hop flips the bipartite parity on one side, so 𝒟L(q)𝒟 = L(−q) at every complex q and, at real q, 𝒟L𝒟 = conj(L). Both are ±1 sign rearrangements, so the residual is EXACTLY 0.0 and not a machine zero. The content is the other half: σ(rev(c)) = w(N−1) − σ(c), so the reflection rescales every gauge sign by ONE global factor (−1)^((p+q)(N−1)), hence 𝒟 commutes with R iff that character is even and anticommutes otherwise, never anything between. Commuting ⟹ 𝒟 restricts to each R-sector, the sector is a real family and its spectrum conjugation-closed; anticommuting ⟹ the gauge swaps the two sectors, so what it closes is the PAIR, the spectrum of one being the conjugate of the other, and not either sector on its own. It SUBSUMES the path-k arc's odd-N effect (at p+q=3 the criterion reads 'N odd'; at odd N every block commutes). SUFFICIENT, not necessary. Gauge and fold are independent levers: (0,3)/(2,3)@N=6 are fold-fixed yet anticommute, (1,3)@N=4 commutes without being fold-fixed. Completes PROOF_CODIM1_BY_ADDITIVITY §7's open clause, 'P, Q, 𝒟, T all commute with R up to a block-global sign', which never says when the sign is −1. Scope read live: Δ=0 and no longitudinal field, each adding an imaginary diagonal a sign matrix cannot reach. Gate BipartiteGaugeCriterionTests; reading experiments/spectral/F89_PATH_K_DIABOLIC.md and the arc sideways_spin_ladder",
            _ => new BipartiteGaugeWitness(), RequiresN: false),
        new("sectorbraid", "the Multi-Sector Monodromy verdict, live: is the F89 (1,2) octic's S₈ braid CONFINED to the (1,2) coherence orbit or SHARED across the joint-popcount sectors of L(q)? N-DEPENDENT (the finding): CONFINED to the D₄ orbit {(1,2),(2,1),(2,3),(3,2)} at N=4 (the dense half-filled core (2,2) is braid-free, a Door-C echo), but SPREADS at N=5 to a symmetric 12-sector diamond INCLUDING the dense core (2,2), splitting into two cross-fold-conjugate families of 6 that carry a BYTE-IDENTICAL shared eigenvalue λ (same branch point). Mechanism = free-fermion/AT additivity: the |bra−ket|=1 SE-DE rung's EP is invariant under a diagonal mode-spectator (so (1,2)≡(2,3)≡(3,4) byte-identically) and Family B is the F89d cross-fold image λ↦−λ̄−2N; membership = {|bra−ket|=1, popcounts∈[1,N−1]} ∪ cross-fold. The λ value is a γ-driven EP OFF the AT rate lines (Re λ not −2·integer at real loci); its single-particle-level construction is the open piece. Live: MultiSectorMonodromyCensus.Run(N) (~15s at N=4, ~2min at N=5) + the additivity-embedding gate at a real reference locus. Default N=4; --N 5 for the generic spread. Reading experiments/spectral/F89_MULTI_SECTOR_MONODROMY.md; sibling of --root crossfold (F89d) and --root galoismonodromy",
            c => new SectorBraidWitness(c.Parser.HasFlag("N") ? c.N : 4), RequiresN: false, HonorsOptionalN: true),
        new("f155", "F155 live (proof PROOF_F155_PHYSICAL_GENERATOR_POLARITY_BREAK.md, typed PhysicalGeneratorPolarityBreak): the polarity break of the PHYSICAL (no-jump) generator rho -> -i(H rho - rho H+) for H = A + iB with both parts Hermitian is ONE diagonal bilinear form, asymmetry = 4^(N+1) * sum over bit_b-ODD Pauli strings of (-1)^#Z * a_sigma * b_sigma. DIAGONAL: distinct strings never pair, so only strings carried by BOTH halves contribute and bit_b-odd content in A is necessary and NOT sufficient. F113 is the Z-diagonal special case (corollary 10), which is the parent edge. The witness runs TWO routes against each other at inspect time: the closed form is exact arithmetic on Pauli coefficients and builds no matrix, the measurement builds the 4^N x 4^N generator and reads the asymmetry off the palindrome residual at sigma = 0. Eight configurations at N=2 (four at N=1, five at odd N above 1, six at even N above 2, since the disjoint-supports case needs two sites, the PT dimer is an N=2 object, and the cancelling zero needs equally many gain and loss ends), incl. the positive control A = B = Z_0 at exactly -4^(N+1), the textbook PT dimer balanced at its OWN exceptional point (the quantity is a detuning x gain-imbalance meter, not a PT meter), and the F113 configuration read under Pi_X, which is SILENT rather than balanced (both +-i norms individually zero). The tolerance is a LAW and it takes TWO numbers: |residual| / (eps * ||M_anti||^2) says how closely the routes agree, and |closed form| / (eps * ||M_anti||^2) says whether the measured route could have refuted them at all, since the asymmetry is bilinear in (A, B) while the noise floor is quadratic in the larger half. A reading whose signal is under its own noise is marked NOT INFORMATIVE rather than passing quietly. Which zeros are bit-exact is REPORTED rather than assumed. Default N=2; --N up to 5. NOT the commutator -i[H, .] of F112 and NOT the full Lindbladian; that conflation is the error docs/CAUGHT_ERRORS.md records in its 2026-06-20 entry and that entry's 2026-08-19 sequel",
            c => new PhysicalGeneratorPolarityBreakWitness(c.Parser.HasFlag("N") ? c.N : 2),
            RequiresN: false, HonorsOptionalN: true),
        new("monodromymirror", "how the F89 palindrome reaches the octic monodromy: the mirror SPLITS at the Galois boundary. C-K: the q↦−q̄ reflection (from L(q)*=L(−q̄)) intertwines the monodromy (σ_K = identity in the aligned labelling, each cluster EP carries the same braid as its mirror; forced by L(q)*=L(−q̄)), the branch-locus palindrome lifted from the seams' positions to their braids. C-T: the Re=−4 spectral fold induces a non-central strand involution σ_T (four fixed on the fold + two mirror-twin 2-cycles) that does NOT commute with the monodromy (commuting with the full S_8 would force it central, but Z(S_8)=1), so it is not a loop-independent symmetry of the braiding (conjugation by it is still an inner automorphism of S_8). The braid-level sibling of --root galoismonodromy and --root branchpalindrome; the from-below ground of reflections/ON_WHO_WATCHES_WHOM.md",
            _ => new MonodromyMirrorWitness(), RequiresN: false),
        new("secondclock", "the stitch: the {0,2}/half-filling coherence (the second clock) is ONE mode whose regime = map(band degeneracy, dispersion) — joining the EP horizon, the structural ceiling, and the gradual star into one node (live N=4 full-Liouvillian gate)",
            _ => new SecondClockRegimeWitness(), RequiresN: false),
        new("starseam", "the star's frozen seam: the longest-lived coherence never un-freezes (N≥5) — its survivor is the [H,A]=0 commutant (1,1) coherence, frozen by construction, the survivor iff g2=4/(N−1)≤1; N=4 (4/3>1) un-freezes (the (2,2)/K₄ outlier). The third member of chain(SE-EP)/ring(frozen crossing)/star(frozen commutant): the structural ceiling read dynamically",
            _ => new StarFrozenSeamWitness(), RequiresN: false),
        new("niven", "the Niven root: Niven's theorem on the SE angles 2π/(N+1) and π/(N+1) is the number-theoretic ceiling on the spectrum's closed forms. For the uniform open XX chain with one dephased endpoint the exact Niven rationality belongs to F65's first-order coefficient comb a_k = (4/(N+1))·sin²(kπ/(N+1)): α_k^full = γ₀·a_k + O(γ₀³/J²), so α_k^full/γ₀ = a_k + O((γ₀/J)²) and no exact finite-γ₀/J full-L rationality is claimed. N=4 is the first golden on the two SE faces (band edge = φ); the arithmetic root of the small-N specials",
            _ => new NivenRationalityRootWitness(), RequiresN: false),
        new("transition", "F124 the band-edge transition invariant: the full bond-transition matrix M[b,k]=⟨ψ_k|V_b|ψ_1⟩ (all N modes) has ‖M‖_F² + λ_min(MMᵀ) = z = 2 exactly (‖M‖_F²=2−E, λ_min=E=(4/(N+1))sin²(π/(N+1))). The real content λ_min=E is the Dirichlet-edge coupling (an SSH/Peierls edge effect); frame reading λ_min=σ_min²=the lower frame bound, kernel = the K-partner ψ_N. Only the band-edge carrier makes staggered the genuine minimum (interior carrier → sum<2); the location dictionary k=2..N gives λ_min=0",
            _ => new BandEdgeTransitionInvariantWitness(), RequiresN: false),
        new("resolution", "F124's conditioning read as a defect-localization RESOLUTION LIMIT: σ_min=√E the reconstruction floor (the lower frame bound), κ=λ_max/λ_min ~ N² the noise amplification, contrast σ_max/σ_min=√κ ~ N (a staggered q=π zone-boundary defect √κ ~ N times harder to localize, matched-filter SNR); the worst direction is F124's staggered λ_min eigenvector (the q=π diffraction limit); the floor σ_min ~ (N+1)^(−3/2), E·(N+1)³ → 4π². One object in three trades (inverse problem / observability Gramian / optics MTF). NOT the decoder's 1.5 ambiguity",
            _ => new BandEdgeResolutionLimitWitness(), RequiresN: false),
        new("decoder", "reading power measured live: Fisher information vs Q per readout basis - resolution grows with the Q-factor and is monotone on the seven-point sampled grid. Q=1 is the lowest sampled endpoint, not an EP; the relevant N=4 EP Q*=1.87874 is unsampled, so there is no EP verdict",
            c => new ReadingPowerWitness(c.Parser.HasFlag("N") ? c.N : 4),
            RequiresN: false, HonorsOptionalN: true),
        new("flow", "the single-excitation population flow to 1/N",
            c => BuildFlowRoot(c.Parser, c.N)),
        new("surface", "the sterile<->birth-canal boundary computed as a live surface in gamma-profile " +
            "space (N=5): the light-freeze mechanism read through every lens (the whole surface, not the " +
            "s*=0.709 line)",
            c => new BirthCanalSurfaceWitness(
                    grid: c.Parser.OptionalDouble("grid") is { } g ? (int)g : 9),
            RequiresN: false),
        new("reduction", "the birth-canal boundary as a Liouville sector reduction: the |1-exc><vac| (0,1) " +
            "block (N-dim, validated vs the full witness at N=5, runs past it) and the {0,2} junction where it " +
            "crosses to the coherence-horizon mode at N>=6",
            c => new SectorReductionWitness(
                    c.Parser.HasFlag("N") ? c.N : 5,
                    c.Parser.OptionalDouble("gamma") ?? 0.5,
                    TopologyKind.Chain),
            RequiresN: false, HonorsOptionalN: true),
        new("exceptional", "F50 AT EXCEPTIONAL COUPLINGS (proof PROOF_WEIGHT1_DEGENERACY.md, claim " +
            "ExceptionalCouplingSetClaim): the count d_real(Re = −2γ) = the weight-1 commutant's dimension (2N on " +
            "every connected graph with equal Heisenberg bonds but the triangle K₃, which has 2N+2) holds at every γ/J outside the finite set E(N, G) of positive " +
            "roots of det(B_pp + 2γ) on the diagonal joint-popcount blocks. The witness recovers every block " +
            "polynomial EXACTLY over ℤ[i] (dim+1 Berkowitz determinants on the repo's own blocks, integer " +
            "interpolation), checks the builder's dissipator diagonal against the cell's Hamming count exactly (the " +
            "leading coefficient Π(2 − 2·Hamming) then follows as det D), counts and isolates the " +
            "positive roots by Sturm's theorem, certifies the pinned minimal polynomials by exact division where the " +
            "gate pins them (N = 2 chain; N = 3 chain and K₃; N = 4 chain, ring, star, complete), reads the " +
            "multiplicity at rational points exactly over ℚ(i), and MEASURES the count at −2γ generically and at " +
            "every point with the nullity beside it, plus the chain's gap on both sides of min E (the handover " +
            "1/Q*_gap). Pauli book, J = 1. Args: --N (2..4, default 3), --topology chain|ring (N ≥ 3)|star|complete",
            c => new ExceptionalCouplingWitness(
                c.Parser.HasFlag("N") ? c.N : 3,
                c.Parser.OptionalString("topology")),
            RequiresN: false, HonorsOptionalN: true),
        new("zeno", "F50's ZENO END, Theorem E (proof PROOF_WEIGHT1_DEGENERACY.md, The Zeno end and the dispersion, " +
            "Which filling lasts longest; claim ExceptionalCouplingSetClaim): as the rates grow the populations of every " +
            "block (p,p) relax under the ferromagnet. Recomputed at inspect time on the repo's PauliHamiltonian and " +
            "Liouvillian blocks, exactly: 2 L_p = n_B − (Σ XX + YY + ZZ)_p, (A²)_PP = 8 L_p at the given Δ, the lift " +
            "L_p F_p = F_p L_site, the token gap = λ₁ in every block by Jacobi's rule on Bareiss minors at two " +
            "rationals verified on the site Laplacian (a theorem on the chain and the star, the outside route read on the " +
            "ring), and the detuning weights of Theorem E (d) against their closed forms; read on the Liouvillian at " +
            "x = J/γ = 0.02, 0.04: the leading coefficient 2λ₁ per block and the filling the ZZ term picks, " +
            "the split (block p's slowest level less block 1's)/x⁴ against the detuning form with its x² law. Pauli book, " +
            "J = 1, γ = 1. " +
            "Args: --N (chain, star 4..7; ring 5..7; default 5), --topology chain|ring|star, --delta (default 1)",
            c => new ZenoEndWitness(
                c.Parser.HasFlag("N") ? c.N : 5,
                c.Parser.OptionalString("topology"),
                c.Parser.OptionalDouble("delta") ?? 1.0),
            RequiresN: false, HonorsOptionalN: true),
        new("pinned", "F153, the pinning criterion recomputed live: every one of the (N+1)² joint-popcount " +
            "blocks read ENTRY-WISE (no eigensolver, residuals compared to 0.0 exactly), showing that exactly " +
            "4N of them sit entirely on the Absorption floor Re λ = −2γ|p−q|, namely those with min(p,q) = 0 " +
            "or max(p,q) = N. --delta selects the ZZ anisotropy: at Δ≠0 the pinned diagonal is constant only " +
            "on the REAL axis, which is the half an XY-only reading drops. That sweep is the criterion's " +
            "UNIFORM-γ scope; the node 'the γ fence, spectral half' carries the site-resolved side, where a " +
            "pinned block of dimension above one leaves its floor and only the four one-cell blocks do not",
            c => new PinnedBlockFloorWitness(
                    c.Parser.HasFlag("N") ? c.N : 4,
                    c.Parser.OptionalDouble("J") ?? 1.0,
                    c.Parser.OptionalDouble("delta") ?? 1.0),
            RequiresN: false, HonorsOptionalN: true),
        new("fermionfloor", "the free-fermion floor of the number-changing (n, n+1) blocks " +
            "(docs/proofs/PROOF_CHAIN_GAP_DOMINANCE.md read block by block, on F86's own block builder): " +
            "every block of the uniform open XY chain holds exactly N modes at Re λ = −2γ₀, P_n·c_k·P_(n+1), " +
            "certified by an integer lower bound (the Jordan-Wigner family closed under hopping as ± the " +
            "chain adjacency) meeting a mod-p upper bound, and counted again by the block spectrum. The " +
            "uniform Dicke probe sees only the floor modes even under the chain reflection of the coherence; " +
            "in the (1,2) block they carry the k-labels of F89's F_a set. Open chain only: on the ring the " +
            "interior Δn = 1 blocks hold no floor at N = 4..8 (PROOF_RING_GAP_DOMINANCE). This floor is " +
            "what the slowest-rate sterile reading sees wherever it is the slowest layer, Q-flat at every chromaticity; it splits off " +
            "orthogonally, so no exceptional point of a block involves it. The certificate is " +
            "computed at whatever N is asked; the tests pin N = 2..6. --N (2..7, default 5), --Q (default 2), --gamma (default 0.05)",
            c => new FreeFermionFloorWitness(
                    c.Parser.HasFlag("N") ? c.N : FreeFermionFloorWitness.DefaultN,
                    c.Parser.OptionalDouble("Q") ?? FreeFermionFloorWitness.DefaultQ,
                    c.Parser.OptionalDouble("gamma") ?? FreeFermionFloorWitness.DefaultGammaZero),
            RequiresN: false, HonorsOptionalN: true),
        new("floorsplit", "F86's K split by the free-fermion floor: in the c = 2 block the Jordan-Wigner " +
            "family's span is closed under every single bond (checked in integers) and under L and L†, so " +
            "K_b = 2·Re⟨ρ|S|∂ρ/∂J_b⟩ splits into floor², rest² and the interference between them (its two " +
            "halves read apart), read at each bond's canonical Q_peak and envelope time. The sum meets ResonanceScan at the same Q; the " +
            "floor term meets its single-particle closed form (t·e^(−4γ₀t) times a function of J·t). " +
            "--N (4..8, default 6), --gamma (default 0.05)",
            c => new FloorSplitWitness(
                    c.Parser.HasFlag("N") ? c.N : FloorSplitWitness.DefaultN,
                    c.Parser.OptionalDouble("gamma") ?? FloorSplitWitness.DefaultGammaZero),
            RequiresN: false, HonorsOptionalN: true),
        new("compresseddensity", "F154 compressed density, live physical N=11 (1,1) reading: a " +
            "mirror-balanced profile has nonzero C_0 and breaks the conditional F154 identity; " +
            "the separate interval decomposition remains valid and the zero-frequency I/Q " +
            "witnesses reach both block-wide endpoints. Fixed N=11 XY, complete frequency " +
            "spaces; no finite-J Liouvillian claim",
            _ => new CompressedDensityN11Witness(), RequiresN: false),
        new("seedrung", "F143, the seed rung in closed form, recomputed: the Gram matrix G = W² of squared " +
            "DST-I mode amplitudes equals (1/M)·(𝟏𝟏ᵀ + (I + R)/2) at M = N+1, so spec(G) = {0 with " +
            "multiplicity ⌊N/2⌋, 1/M with multiplicity ⌈N/2⌉−1, 1 simple} and the kernel is exactly the " +
            "chiral-ODD mode sector. 2M·G is an INTEGER matrix, so all three eigenrelations are certified in " +
            "long arithmetic with no eigensolver and nothing to tolerate; the one floating-point statement, " +
            "W² against the closed form, is swept N = 2..40 and reported as a multiple of ε·M rather than " +
            "against a threshold. Carries both fences live: bond disorder (the closed form breaks, the " +
            "involution does not) and the Heisenberg chain (where the mode reflection is not an involution " +
            "at all)",
            c => new SeedRungGramWitness(c.Parser.HasFlag("N") ? c.N : 9),
            RequiresN: false, HonorsOptionalN: true),
        new("ringband", "F170, the XY ring's frozen band at odd N (proof PROOF_RING_FROZEN_BAND.md, typed " +
            "RingFrozenBandClaim), recomputed: for generic (J, δ) every diagonal rung (p, p) of the spin ring has " +
            "kernel dimension exactly ⌊N/2⌋ at the frozen root −4γ̄ on the R₉₀ locus, and N − 1 at the uniform " +
            "point for all but finitely many J, all of it lowest weight on the bottom rung, because each rung is " +
            "a fixed-flux ring (wrap sign (−1)^(p−1), checked matrix against matrix) and at odd N no two " +
            "plane-wave momenta add up to π. Every count is an exact GF(p) rank on a block cut from a Pauli spin " +
            "ring, certified where it meets the floor, and where the block is small the nullity of the square " +
            "shows the root non-defective; the ladder Ψ = W† steps exactly from one spin ring to the one with " +
            "its wrap bond reversed. Controls: off the locus and one grid step off the root give 0, N = 4 reads " +
            "[2, 4, 2], the single-pair profiles at N = 9 read the gcd excess. Reads are taken at one (J, γ̄), so " +
            "an input on the exceptional set can miss the generic count. Odd N = 3, 5, 7 (7 runs over a " +
            "minute); --gamma sets γ̄, --J the coupling",
            c => new RingFrozenBandWitness(
                    c.Parser.HasFlag("N") ? c.N : 5,
                    c.Parser.OptionalDouble("gamma") ?? 0.25,
                    c.Parser.OptionalDouble("J") ?? 0.75),
            RequiresN: false, HonorsOptionalN: true),
        new("greyroom", "F171, the grey rooms inside the coloured blocks (proof PROOF_GREY_GLASS_LADDER_IMAGES.md, " +
            "the page THE_GREY_GLASS.md, typed GreyRoomLadderImagesClaim), recomputed: under Z dephasing at one rate " +
            "on every site the dissipator is one number −2γk on each Hamming plane of a joint-popcount block (read off " +
            "the committed builder, exactly), and the η ladder Φ (F125's W, SpectatorIntertwiner.BuildW) and the spin " +
            "ladder S⁻ (the transpose of BuildSPlus) carry the boundary block (k, 0) into every block (p, q) whose " +
            "window holds k: on every block of every window the image is built, read on its plane, one-to-one (rank " +
            "mod p = C(N, k), exact), and kept (the intertwining identity A·M = M·A entry for entry in integers; on " +
            "the ring the source's wrap bond is tried at both signs, the one that closes is recorded and read against " +
            "the law (−1)^(ladder steps), each step turning the flux, with one more turn on the odd ring's mixed routes, " +
            "which pass through a corner) or lost (rank of the image beside its motion " +
            "above C(N, k) mod p, exact); the room around it is dim(block) − the Krylov rank of the off-plane cells, " +
            "FreeFermionFloorWitness's routine at every height, modulo two primes, an UPPER bound, certified where it " +
            "meets the image. Must hold: the two ladders commute, the lemma's premise off the builder. Must fail, read " +
            "as losses by rank (reads, kept apart from the theorems): the stagger dropped on every route with a spin step that " +
            "does not fill the corner (0, k), the Heisenberg chain's ZZ term against both ladders from N = 3 on where no bond is " +
            "zero (its (1, 1) at least F140's ⌊N/2⌋ on a palindromic chain, a theorem, exactly ⌊N/2⌋ on the uniform chain, the " +
            "page's read). On the ring the sector reduction to fixed-flux rings " +
            "is docked through F170's witness on its own uniform ring, not on these blocks. The chain's middle-height " +
            "rooms (8 against 6, 22 against 20 at couplings the reflection keeps) and the rings' extra rooms stay " +
            "upper bounds; a loss is exact at the N and profile read. --N (chain 2..6, ring 3..6, default 5), --ring, " +
            "--J (uniform coupling, default 0.75, within ±2), --bonds a,b,... (a profile instead, N − 1 on the chain, " +
            "N on the ring with the wrap bond last), --gamma (default 0.25, in (0, 1]); every coupling and γ snap to " +
            "the grid 1/1024, and every read is scale-free in the couplings",
            c => new GreyRoomLadderImagesWitness(
                    c.Parser.HasFlag("N") ? c.N : 5,
                    ring: c.Parser.HasFlag("ring"),
                    c.Parser.OptionalDouble("J") ?? 0.75,
                    c.Parser.OptionalDouble("gamma") ?? 0.25,
                    c.Parser.OptionalString("bonds")?.Split(',').Select(x => double.Parse(x.Trim(), System.Globalization.CultureInfo.InvariantCulture)).ToArray()),
            RequiresN: false, HonorsOptionalN: true),
        new("litseat", "the centre line at one lit seat (page experiments/seats/THE_CENTRE_LINE_AT_ONE_SEAT.md, typed " +
            "OneLitSeatKrylovChainClaim), recomputed in exact arithmetic: the seat's Krylov chain by Lanczos over ℚ at every " +
            "seat of the uniform XY chain (squared couplings, zero diagonal, length against F157's gcd law); the half-sum's " +
            "premise, the Krylov modes that are their own partner as positive real roots of det(y − (i·h + 2γP_B)) over ℤ[i] " +
            "by Sturm sequences at γ = 1/10, 3/10, 7/10, and the derived count 4^blind·2^(m/2)·(m/2+1)²; the two ladders " +
            "(BuildW, BuildSPlus) against the blocks of L under light at one seat, the commutator entry by entry in " +
            "integers, with a ZZ term as the red control; and the reduction exactly through CentreLineExactCount (both " +
            "sides at the chain 3, 4, seat 1, against four times its Krylov chain 5; the Krylov side alone, 5, 4, 5, of " +
            "the chain 3, 4, 5, 4, whose own blocks are past the counter). --N (3..9, default 5; the ladders up to 6)",
            c => new OneLitSeatKrylovChainWitness(c.Parser.HasFlag("N") ? c.N : 5),
            RequiresN: false, HonorsOptionalN: true),
        new("blockspectrum", "the joint-popcount block spectrum, live: the (N+1)² sector decomposition " +
            "(halved by X⊗N, quartered by the F1 Π orbit -- the 100->50->25 story at N=9), the F1 palindrome " +
            "{λ}={−2σ−λ} reconstructed sector-by-sector (full at N≤7), the (0,1) band-edge Absorption floor " +
            "Re=−2γ at UNIFORM γ, the same sector site-resolved under a γ profile (the generator stays exactly " +
            "+i·(1/2)·𝓛 − 2·diag(γ); the rate law is the Absorption Theorem's per-channel one), and the N=9 " +
            "banked headline read live from chain_N9.json -- the browsable face of the " +
            "SLOW_N9 result (arc block_spectrum_n9)",
            c => new BlockSpectrumWitness(
                    c.Parser.HasFlag("N") ? c.N : 6,
                    c.Parser.OptionalDouble("gamma") ?? 0.5,
                    c.Parser.OptionalDouble("J") ?? 1.0),
            RequiresN: false, HonorsOptionalN: true),
        new("survivor", "the dynamic survival probe: WHERE the longest-lived dissipative mode lives across the " +
            "three physically-grounded topologies - the interior incompleteness coherence on the DISPERSIVE " +
            "ring at even N (aromatics/light-harvesting; its even fillings), the XY chain (polyenes/spin-chains/proton-wire) " +
            "and the odd ring (read) filling-degenerate (a ZZ term picks the chain's half filling, the central pair at odd N), the " +
            "boundary hub coherence on the hub-localized central-spin STAR (NV/quantum-dot/mediator, the " +
            "counterexample); lifetime <n_XY> ~ Q^2/N^2, ring/chain -> 4 (model-independent)",
            c => new IncompletenessSurvivorWitness(
                    c.Parser.HasFlag("N") ? c.N : 6,
                    c.Parser.OptionalDouble("q") ?? 1.5),
            RequiresN: false, HonorsOptionalN: true),
        new("stone", "THE STONE (felt_time arc B): the PTF painter closure Sum_i ln(alpha_i), via the CANONICAL " +
            "Symphony FitAlpha on the mode-isolating probe rho_0 = I/d + eps*Herm(mode), reads the mode's first-order " +
            "RATE shift - OUT + sign-coherent (rate-shift) for the soft interior (2,2) mode, IN (frozen) for the " +
            "rigid (0,1) band edge: the TRAJECTORY-level dual of the eigenvalue value/vector split. Probe-state-specific " +
            "(review-pinned, not a universal law), the rate shift certified by sign-coherence; N in 4..5",
            c => new StoneSurvivorClosureWitness(
                    c.Parser.HasFlag("N") ? c.N : 4,
                    c.Parser.OptionalDouble("q") ?? 1.5,
                    c.Parser.OptionalDouble("delta-j") ?? 0.02),
            RequiresN: false, HonorsOptionalN: true),
        new("gradient", "(D) THE CLOSURE FUNCTIONAL (felt_time arc D): the survivor's first-order bond rate shift " +
            "dRe(b) ~ (density-mode gradient at bond b)^2 - the diffusion Rayleigh quotient (amplitude^2). The slow " +
            "survivor is a DENSITY/diffusion mode; a delta-J defect perturbs the local diffusion coefficient, so dRe ~ " +
            "(n(j)-n(j+1))^2, smallest at the no-flux chain ends, mirror-symmetric, Q-invariant at leading order. The eigenvalue-level dual of " +
            "the PTF closure (inspect --root stone). dRe/grad^2 bond-independent, log-log slope ~2; N in 4..5",
            c => new SurvivorDiffusionGradientWitness(
                    c.Parser.HasFlag("N") ? c.N : 4,
                    c.Parser.OptionalDouble("q") ?? 1.5),
            RequiresN: false, HonorsOptionalN: true),
        new("renewal", "THE DEPHASING-FRONT RENEWAL REPRESENTATION (proof PROOF_DEPHASING_FRONT_RENEWAL.md): the " +
            "exact solution of the walk in the light. The single excitation in the light is the clean wave repeatedly " +
            "caught and released, P_n(t) = e^{−Γt}·S_n(t) with the Volterra refill ladder (★), Γ = 4γ. The j=0 " +
            "term is the coherent front, the j≥1 halo the incoherent refill; the ladder closes to " +
            "Ŝ(p,z) = 1/(√(z²+a²)−Γ), a = 4J·sin(p/2), with the diffusive pole D = 2J²/Γ (the F123 sibling). Six " +
            "from-below checks: renewal-vs-RK4, probability conservation, the coherent-front Bessel identity, the " +
            "Γ=0 clean-wave limit, the Haken-Strobl plateau, the I₁ Airy constant. Typed: DephasingFrontRenewalClaim",
            c => new DephasingFrontRenewalWitness(
                    c.Parser.HasFlag("N") ? c.N : 27,
                    seed: null,                                       // interior seed = N/2
                    j: c.Parser.OptionalDouble("J") ?? 1.0,
                    gamma: c.Parser.OptionalDouble("gamma") ?? 0.15),
            RequiresN: false, HonorsOptionalN: true),
        new("record", "THE RECORD LAWS (F135 + F136, proofs PROOF_RECORD_PARITY_LAW.md + PROOF_RECORD_LETTER_LAW.md): " +
            "who records, and WHAT. Under H = Σ Δ·ZZ from |+⟩^⊗N every pair page is closed-form for all t (the " +
            "Absorption substrate); at t* = π/4 the watcher-ratio parities decide (even → perfect record, odd → " +
            "blind, non-integer → 1−h₂((1+β)/2)), and the shared dressers' parity picks the family: all even + " +
            "write bond → pointer record of Z_S, all odd → Bell record (letter = dresser parity, m odd YY / m even " +
            "XX, zero pointer content), mixed → dark. Bell pays both sites, pointer only the witness, watching the " +
            "writers is free; a pendant S role-swaps; anti-pointer redundancy is not deg-bounded (K_{R+1,2}); " +
            "fully-witnessed worlds = stars + K_N, girth ≥ 5 + leafless = dark. The battery recomputes every case " +
            "closed-form-vs-full-state at inspect time. Typed: RecordParityLawClaim + RecordLetterLawClaim",
            c => new RecordLawWitness(c.Parser.OptionalDouble("gamma") ?? 0.05),
            RequiresN: false),
        new("divisor", "THE R90 FROZEN DIVISOR (F140, proof PROOF_R90_FROZEN_DIVISOR.md): a mirror-balanced locus that " +
            "pins the decay rate −4γ̄ at EVERY coupling, at least ⌊N/2⌋ modes deep. On F91's anti-palindromic " +
            "locus (every reflection pair of " +
            "site rates carrying the same total) the single-excitation corner block holds λ = −4γ̄, one frozen " +
            "mode per balanced pair, hearing only the MEAN dephasing rate: not J, not the individual rates, nothing of " +
            "the Hamiltonian. No symmetry is behind it: the cell mirror τQ fixes 2⌊N/2⌋ anti-diagonal cells, an " +
            "involution's even rooms exceed its odd rooms by exactly its fixed count, an odd operator must " +
            "overflow, and the even diagonal pairs tax half away. The four corners p,q ∈ {1, N−1} carry, the " +
            "root picked by gamma-fold parity, and on the Heisenberg chain, on the census profile, nothing else " +
            "does (at the uniform point the orbit sums T_2 and T_{N−2} carry the roots further); the confinement " +
            "is the ZZ term's quarticity rather than the diagonal it puts on h, and `--chain xy` shows the " +
            "same root spreading at the same multiplicity. " +
            "Off the locus, partial balance yields NOTHING. Every " +
            "multiplicity is an exact GF(p) rank, never an eigensolver (the departing modes sit at spacing " +
            "J^{2d}, where a float count would lie). Typed: FrozenDivisorClaim",
            c => new FrozenDivisorWitness(
                    c.Parser.HasFlag("N") ? c.N : 6,
                    c.Parser.OptionalDouble("gamma") ?? 0.09,
                    c.Parser.OptionalDouble("J") ?? 0.75,
                    string.Equals(c.Parser.OptionalString("chain"), "xy", StringComparison.OrdinalIgnoreCase)
                        ? DivisorChain.Xy
                        : DivisorChain.Heisenberg),
            RequiresN: false, HonorsOptionalN: true),
        new("trichotomy",
            "the chain/ring/star survivor trichotomy as one sweep: carbon un-freeze read (RouteSweep) + absolute Δn-seam read",
            c => new TrichotomyWitness(
                    c.Parser.HasFlag("N") ? c.N : 6,
                    c.Parser.OptionalDouble("q") ?? 1.5),
            DefaultDepth: 2, RequiresN: false, HonorsOptionalN: true),
        new("between", "the in-between navigator (six axes: crossover/jdefect/interior/spiral/approach/ep)",
            c => BuildBetweenRoot(c.Parser, c.N)),
        new("qudit", "F121 qudit partial palindrome, recomputed live",
            c => BuildQuditRoot(c.Parser), RequiresN: false),
        new("oneratio", "ONE RATIO OF STEP TO WIDTH (proof PROOF_ONE_RATIO_STEADY_CURRENT.md, witness " +
            "OneRatioSteadyCurrentWitness): a hopping chain J·Σ(XX + YY) + Σ h_n Z_n under Z-dephasing at a rate per site, " +
            "with a steady current kept by a return jump from the last site to the first (one excitation) or by two baths at the ends. " +
            "Where the energy step of every bond, 2(h_(n+1) − h_n), stands in one ratio τ to its pair width, " +
            "2(γ_n + γ_(n+1)) plus the drive's share, the one-body matrix ⟨c_b†c_a⟩ of the steady state holds no entry beyond nearest neighbours, every " +
            "neighbour entry is (τ + i)·η/(4J), and the current η is the classical hopping value, at every J. Recomputed " +
            "live and exactly over ℚ(i): the bridge from the full Lindbladian at N = 3, the steady state by elimination, " +
            "the closed form against it, and a control with another ratio on one bond, whose far entries must appear. " +
            "Args: --N (default 4, from 3 to 8), --drive R|B (default R), --tau p/q (default 1), --J p/q (default 1), " +
            "--rate p/q (default 1)",
            c => BuildOneRatioRoot(c.Parser, c.Parser.HasFlag("N") ? c.N : 4),
            RequiresN: false, HonorsOptionalN: true),
        new("blind", "F157 THE BLIND SEAT (proof PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md, claim " +
            "SeatCutBlindnessClaim): put the watching on ONE seat and count what it cannot touch, " +
            "blind(j) = N − rank of the seat's Krylov matrix, read live from GF(p) ranks at two primes with no " +
            "eigensolver (an upper bound on blindness) and checked against the uniform closed forms (gcd(2j+1, N) − 1)/2 with the ZZ term " +
            "and gcd(j+1, N+1) − 1 without. The span dim ker L_SE(j) = 1 + dim commutant(H|_W) is a second, " +
            "independent elimination, and equals 1 + blind(j) exactly when H is simple on the Krylov complement. " +
            "Args: --N (default 7), --chain xy, --bonds 1,1,0,1,1",
            c => BuildBlindSeatRoot(c.Parser, c.Parser.HasFlag("N") ? c.N : 7),
            RequiresN: false, HonorsOptionalN: true),
        new("blindlocus", "F157 ON THE ANISOTROPY AXIS (proof PROOF_BLIND_SEAT_SPAN_AND_NODE_LEMMA.md " +
            "Lemma J, claim SeatCutBlindnessClaim, witness SeatBlindnessDeltaLocusWitness): F157's two " +
            "closed forms are stated at two POINTS of one axis, the isotropic Delta = 1 and the XY Delta = 0. " +
            "Carry the knob. ON THE UNIFORM OPEN CHAIN one integer governs the whole axis, the " +
            "NODE MODULUS N_node = |N - 1 - 2j|, the difference in size between the two pieces the seat cuts " +
            "the chain into (the committed pages carry a bare d for the XY node count gcd(j+1, N+1), " +
            "which is a DIFFERENT integer: at N = 9 seat 2 that one is 1 and this one is 4): an END seat " +
            "is blind 0 at every Delta; at N_node = 0, the " +
            "reflection-fixed centre seat, the seat is blind at EVERY Delta and the count is (N-1)/2; " +
            "otherwise it is blind exactly at Delta_k = sin((j+1)k*pi/N_node)/sin(j*k*pi/N_node) over those " +
            "k = 1..N_node-1 whose denominator does not vanish (a k with N_node | j*k is a POLE and contributes " +
            "no Delta; the locus is EMPTY exactly when N_node | j), and the two " +
            "committed gcd laws are that set's two sections. Reported as an INTEGER polynomial (a Chebyshev " +
            "resultant over Z by Bareiss), so the irrational members are named rather than printed as doubles, " +
            "and cross-checked against a GF(p) Krylov rank at every rational point of the locus. " +
            "Args: --N (default 9)",
            c => new SeatBlindnessDeltaLocusWitness(c.Parser.HasFlag("N") ? c.N : 9),
            RequiresN: false, HonorsOptionalN: true),
        new("nodepair", "PROOF_NODE_PAIR_RESOLVENT live exact witness: the symmetry-free node-pair " +
            "resolvent zero, its nonzero control, the fixed-diagonal off-diagonal-only bond " +
            "factorization behind the " +
            "uniform-centre iff, and the r = 0,+1,-1 exceptional fences. For each baseline blind energy, " +
            "the fixed-diagonal zero-free Jacobi same-energy iff holds at any seat; the uniform-centre " +
            "family also has total-count equality; off-centre arms may acquire new blind energies, " +
            "as the live N=6 birth shows.",
            _ => new NodePairResolventWitness(),
            RequiresN: false, HonorsOptionalN: false),
        new("depol", "F5 THE DEPOLARIZING ERROR AS A BOUND AND ITS ATTAINMENT (registry F5, claim " +
            "F5DepolarizingErrorPi2Inheritance, gate simulations/mirror/f5_depolarizing_attainment.py): the rate shortfall " +
            "2σ − r_max is at least (2/3)σ for every H, equal exactly when ad_H has an eigenvector among " +
            "the operators traceless on every site; off the isotropic class a Pauli channel's bound is " +
            "2 Σ_l min_P γ_P^l with the fast span in place of E. Three computations meet at inspect time: " +
            "the certificate (a commuting string of the fast span, [H, P] = 0 on Gaussian integers, and " +
            "30 L(P) = −(2σ − bound) P entry by entry, exact), the fastest rate off the dissipator over all " +
            "4^N strings (exact), and the spectrum with the general criterion (floats, the rounding read against " +
            "eps ‖L‖_F). A generic chain is read beside every non-generic row so the witness cannot silently " +
            "lose the ability to report a strict bound. Args: --N (2..4, default 3), --model heisenberg|xy|xx|ising|xxz2|" +
            "dm|heisdm|isingx|ladder|generic, --rates 3,7,11 (per-site totals in tenths), --pauli 1:5:7,2:9:4,1:3:8 " +
            "(X:Y:Z per site in tenths, an anisotropic Pauli channel)",
            c => new DepolarizingAttainmentWitness(
                c.Parser.HasFlag("N") ? c.N : 3,
                c.Parser.OptionalString("model"),
                c.Parser.OptionalString("rates"),
                c.Parser.OptionalString("pauli")),
            RequiresN: false, HonorsOptionalN: true),
        new("twoend", "F158 THE PALINDROME AS A COUNT OF THE TWO ENDS (proof " +
            "PROOF_PALINDROME_TWO_END_COUNT.md, claim PalindromeTwoEndCountClaim): the spectrum pairs about " +
            "−σ exactly when dim ker L = dim ker(L + 2σ), so the criterion is two nullities compared and there " +
            "is no operator to find and no subspace to sample. Three computations meet at inspect time: the two " +
            "nullities by GF(p) elimination on the Liouvillian, the SAME two dimensions from Lemma 1's operator " +
            "conditions by a route that never forms L, and the palindrome itself by the characteristic-polynomial " +
            "identity. A break is printed beside the canonical row so the witness cannot silently lose the " +
            "ability to report one. Args: --N (2..4, default 3), --deph Z.Z, --field X.X, --topology chain|ring|" +
            "complete",
            c => new PalindromeTwoEndCountWitness(
                c.Parser.HasFlag("N") ? c.N : 3,
                c.Parser.OptionalString("deph"),
                c.Parser.OptionalString("field"),
                c.Parser.OptionalString("topology")),
            RequiresN: false, HonorsOptionalN: true),
        new("twoendstrings", "F158 ON PAULI STRINGS (proof PROOF_PALINDROME_TWO_END_COUNT.md, the second " +
            "corollary to Lemma 1 and section (f5); claim PalindromeTwoEndCountClaim): for Pauli-string jumps each " +
            "end of the spectrum is the commutator with H on a span of strings, the dark ones (commuting with " +
            "every jump) for ker L and the lit ones (anticommuting) for ker(L + 2σ), 2^N strings under one " +
            "dephasing axis per site, where L has 4^N columns. The counts are GF(p) upper bounds, the smaller over " +
            "two primes, and single strings give exact " +
            "lower bounds; a colouring certifies the palindrome, a one-jump word with a nonzero trace rules it " +
            "out, and so does a far upper bound below a near lower bound; the kernels lifted from GF(p) and " +
            "checked exactly raise the lower bounds (a far vector's square that is not a multiple of 1 counting at " +
            "the near end), certify the palindrome where a lifted far vector squares to a nonzero multiple of 1, " +
            "and certify it where the far end's lower bound with them meets the near end's upper bound; where no exact " +
            "reading applies the ranks give evidence, or, where they read the far bound above the near one, nothing " +
            "(Undecided), the verdict saying which. At N <= 4 and XYZ bonds the dense " +
            "witness twoend is read beside it. " +
            "Args: --N (2..12, default 3), --deph Z.Z, --field X.X, --topology chain|ring|complete, --bonds " +
            "XYZ|XY|ZZ (default XYZ); a span past 2^16 strings (many undephased sites) is refused at inspect time",
            c => new PalindromeStringSpanWitness(
                c.Parser.HasFlag("N") ? c.N : 3,
                c.Parser.OptionalString("deph"),
                c.Parser.OptionalString("field"),
                c.Parser.OptionalString("topology"),
                bonds: c.Parser.OptionalString("bonds")),
            RequiresN: false, HonorsOptionalN: true),
        new("colourlaw", "THE COLOUR LAW, F169 (proof PROOF_HEISENBERG_COLOURS_OFF_THE_LETTERS.md, claim " +
            "HeisenbergColourLawClaim): Heisenberg bonds on a connected graph, every site watched along one integer axis, " +
            "fields of any direction; the palindrome holds exactly when a colour perpendicular to every axis carries every " +
            "field, proven on every connected graph. The witness " +
            "computes the far kernel's dimension from the commutator in the Pauli-string basis, fields included and without " +
            "the proof's split, over GF(p), beside the law's prediction, on a tree, the triangle, rings with a right hinge at " +
            "every site, a ring under one axis, K4, the theta graph and K3,3",
            c => new HeisenbergColourLawWitness(),
            RequiresN: false),
        new("isingcascade", "THE CASCADE ON THE ISING CHAIN (experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md, claim " +
            "IsingChainCascadeClaim): a transverse-field Ising chain with a Z field on its last site and light along Y on its first " +
            "alone is a palindrome at every length, carried by a sum of up to N + 1 strings; with every bond and transverse field on, a Z " +
            "field on any site before the last breaks it. Live, in integers and fractions: the element against the commutator up to " +
            "64 sites, the hopping matrix read off the commutators and its null vector, L on every even product (all 4^N strings) " +
            "acting on each factor as that matrix with the light added, both ends with and without the breaking field and under two other lights, " +
            "and how far one weak such field moves that sum's eigenvalue, the second-order coefficient as one fraction from two " +
            "linear systems, the page's integral beside it in floats. Args: --N (2..5, default 4), the length for the ends and the shift, and the largest for the even products",
            c => new IsingChainCascadeWitness(c.Parser.HasFlag("N") ? c.N : 4),
            RequiresN: false, HonorsOptionalN: true),
        new("complement", "THE COMPLEMENT CONNECTION (proof PROOF_PALINDROME_COMPLEMENT_CONNECTION.md, claim " +
            "PalindromeComplementConnectionClaim): with one single-site Pauli jump on every site, turned to Z, " +
            "the near count of F158 is the number of components of H's hopping graph over bitstrings and the far " +
            "count the number of good components of its union with the complement image (flat sections of " +
            "d_y/d_x = H_xy/H_x̄ȳ); the palindrome holds exactly when every component is good. Undephased sites that " +
            "keep a letter (--bonds ZZ) split H into sectors and both counts into sums of hom counts (Theorem 4, the " +
            "cross-sector part printed apart); a site that keeps no letter is decided by the string route. The " +
            "witness prints Theorem 1's rule (one common axis), Theorem 3's (mixed axes: two axes, every field along " +
            "the third letter) or Theorem 5's (one undephased site under Heisenberg bonds: some letter no axis, every " +
            "field along it) beside the reading, and reads twoendstrings on the same row. Args: --N (2..12, default " +
            "3), --deph XZ. (at least one jump), --field X.X, --topology chain|ring|complete, --bonds XYZ|XY|ZZ; a " +
            "row no graph reads needs the string route, whose span past 2^16 strings is refused at inspect time",
            c => new ComplementConnectionWitness(
                c.Parser.HasFlag("N") ? c.N : 3,
                c.Parser.OptionalString("deph"),
                c.Parser.OptionalString("field"),
                c.Parser.OptionalString("topology"),
                c.Parser.OptionalString("bonds")),
            RequiresN: false, HonorsOptionalN: true),
        new("trianglelocus", "THE TRIANGLE'S PALINDROMIC LOCUS AT N = 3 (proof PROOF_ONE_DEPHASED_SEAT.md, " +
            "claim OneDephasedSeatClaim): Heisenberg triangle, jump Z on d alone. With letter fields a " +
            "connected row pairs exactly when it is coloured (A), carries the u<->v swap with a pi rotation about an " +
            "axis perpendicular to z (B), or lies on e2 = 0 with no field on d and fields of equal magnitude " +
            "perpendicular to z on u and v (C); with no field on d and planar fields f_u, f_v exactly when they are " +
            "parallel (A), J_du = J_dv with |f_u| = |f_v| (B), e2 = 0 with |f_u| = |f_v| (C), or on R1 = R2 = R3 = 0 (E); " +
            "with a planar field f_d on d as well exactly when f_u, f_v lie on f_d's line (A), J_du = J_dv with f_v the " +
            "mirror image of f_u in that line (B), or J_du = 0 with f_u perpendicular to f_d, or J_dv = 0 with f_v " +
            "perpendicular to f_d, the three fields summing to zero (D; the singlet row J_du = J_dv, f_u = f_v off the line " +
            "of f_d holds a far element and does not pair); off the plane (fields x,y,z with a z part, connected rows) never with a z part " +
            "on d (F158's odd word Tr(H Z_d)), and with one on u or v exactly when J_du = J_dv and a pi rotation about an " +
            "axis perpendicular to z, along f_d when d has one, carries f_u onto f_v (B; opposite z parts on u and v). " +
            "Recomputes both ends of F158 exactly over Q at the row and on fixed grids (special letter loci over all 27 " +
            "words; planar rows with E's images and corner; rows with a field on d; rows off the plane), the classes beside. Args: --word ZXY, --J 3,6,-2, " +
            "--h 0,1,1; or --J 1,2,6 --fu 8,0 --fv -5,3 for planar fields, with --fd x,y for a field on d, and x,y,z on any of " +
            "the three for fields off the plane; where the row pairs through one far element its operator Schmidt ranks across the three cuts, a " +
            "non-product ruling out every site-local mirror (mirrors conditioned on a site's bits aside); with planar fields " +
            "also the sheet and blindness: the blind dimension of d, the far end by height, the rule for far elements of " +
            "odd height (with or without a field on d), the closed form (with no field on d), and the sheet grid",
            c => new TrianglePalindromeLocusWitness(
                c.Parser.OptionalString("word"),
                c.Parser.OptionalString("J"),
                c.Parser.OptionalString("h"),
                c.Parser.OptionalString("fu"),
                c.Parser.OptionalString("fv"),
                c.Parser.OptionalString("fd")),
            RequiresN: false),
        new("flipblock", "THE BLOCK FROM ONE EXCITATION TO N - 1 (proof PROOF_ONE_DEPHASED_SEAT.md, bullet of that name; " +
            "claim OneDephasedSeatClaim): Heisenberg bonds on a connected graph, jump Z on seat 0 alone, fields perpendicular " +
            "to z elsewhere. The block of a far element homogeneous under Z^N from one excitation to N - 1 solves the bond and " +
            "jump conditions; X^N carries the solutions onto the commutant of the signed Laplacian and P_0 (F157's Theorem A), " +
            "one-dimensional exactly where seat 0 is not blind. Recomputes the block over Q from the bit action and the " +
            "commutant separately, the far elements by height parity, and the N = 3 conclusions (none of even height, odd " +
            "only with the fields on one line) at a seat that is not blind; at N = 4 the descent's rule (none off one line, " +
            "class A's colouring on it, two on the antiparallel locus) and its two conditions, the cyclic space and the " +
            "vectors with seat 0 excited at the vacuum's energy; fixed grids at N = 3, 4, 5. Args: --N 3..5, " +
            "--bonds 0-1:1,0-2:2,1-2:3, --fields '1:3,4;2:5,0' (quoted for the semicolons; no field on 0)",
            c => new DephasedSeatFlipBlockWitness(
                c.Parser.HasFlag("N") ? c.N : 3,
                c.Parser.OptionalString("bonds"),
                c.Parser.OptionalString("fields")),
            RequiresN: false, HonorsOptionalN: true),
        new("sideways", "the sideways spin ladder live: S⁺ = Σ (−1)^l c_l†(·)c_l† intertwines L on Σ-odd " +
            "real-symmetric hopping (residual vs 0.0 exactly, Φ as control), the F125 fold family = the two " +
            "S⁺ chain interiors at p+q̃ = N∓1, " +
            "transport norms = Clebsch-Gordan √(ℓ(ℓ+1)−m(m+1)) at ℓ = (N−3)/2, terminal death at the " +
            "eigensolver floor with a survivors control; chain walk recomputed at inspect time, N ∈ {5, 7} " +
            "(typed: SidewaysSpinLadderClaim)",
            c => new SidewaysSpinLadderWitness(c.Parser.HasFlag("N") ? c.N : 5),
            RequiresN: false, HonorsOptionalN: true),
        new("router", "F116 golden/metallic router, the Z-middle ceiling pair certified live",
            c => BuildRouterRoot(c.Parser), RequiresN: false),
        new("arcs", "the open-arcs ledger: started, not finished, not forgotten",
            _ => OpenArcsInspectableNode.Build(), RequiresN: false),
        new("glossary", "the house language: load-bearing terms in plain words for a stranger (start here)",
            _ => GlossaryInspectableNode.Build(), RequiresN: false),
        new("diagonal", "the one diagonal, recomputed live: the rungs k=popcount(i^j) (rate -2gk), the three " +
            "readings (D-fix/R-anti/judge = the mirror group D4 within a diagonal), the letter orbit " +
            "{Q_X,Q_Y,Q_Z}, and the L_H even-step dynamics (k-parity conserved) - the whole functioning, " +
            "symmetry + dynamics, two three-folds that do NOT form S3 |x| D4 " +
            "(typed: ThreeDephasingDiagonalsOrbitClaim)",
            c => new DiagonalWitness(c.Parser.HasFlag("N") ? c.N : 3,
                                     c.Parser.OptionalDouble("gamma") ?? 0.05),
            RequiresN: false, HonorsOptionalN: true),
        new("mirrorgroup", "the mirror group D₄'s operator algebra, live (the factorization side of " +
            "--root mirror's spectral palindrome): Π_Z = R·D, the dihedral inversion D·Π_Z·D = Π_Y " +
            "(reflections/D_PI_Z_EQUALS_PI_Y), the order-8 closure, and the §3 palindrome split " +
            "generator-by-generator WITH the −2Σγ shift the diagonal witness recenters away (typed: " +
            "MirrorGroupD4Claim)",
            c => new MirrorGroupWitness(c.Parser.HasFlag("N") ? c.N : 3,
                                        c.Parser.OptionalDouble("gamma") ?? 0.05),
            RequiresN: false, HonorsOptionalN: true),
        new("ladders", "the three-ladder hinge, live: girth(ℓ)/rung(k)/moment(j) are not three orthogonal " +
            "axes but the two factors of one F87-hardness coefficient on M = A + γQ, hinged by Q (its spectrum " +
            "is the rung k = N−2k; its action Σ Z_l⊗Z_l projects A's closed walks onto the girth moments). " +
            "P_{m,1} = m·Tr(Q·A^{m−1}) = the girth moments, at every rung (typed: ThreeLadderHingeClaim)",
            c => new LadderHingeWitness(c.Parser.HasFlag("N") ? c.N : 3),
            RequiresN: false, HonorsOptionalN: true),
        new("pascalgram", "F117 Pascal-Gram positivity, live: for a non-bipartite windowed pair of the diagonal cell every #Q class " +
            "at m* is the equal-leg-total sum of squares P_{m*,d} = (m*/d)·Σ_l Σ_k |U|² ≥ 0, so p_{m*}(γ) > 0 " +
            "for every γ>0 (hard at one γ ⟹ hard at all γ). Recomputes the five canonical branch cases " +
            "(d=1/3/5) live from H and reproduces the exact CRT coefficients (typed: WindowedConverseAllGammaClaim)",
            c => new PascalGramPositivityWitness(),
            RequiresN: false),
        new("oddhalf", "F174, the odd half of the trace, live: for H Hermitian and a jump part with Σγ J†J ∝ 1, self-adjoint and " +
            "traceless (positive rates), Tr e^{t(L−μ)} − Tr e^{−t(L−μ)} ≥ 0 at every t ≥ 0, so the first odd centred power sum that is " +
            "not zero is positive. Reads its order and sign exactly over ℚ(i) on two qubits: Pauli strings (k = 3, 5, 7, 9), traceless " +
            "Hermitian involutions (k = 3, 5, 7) and loss with gain on one qubit, positive; each premise broken alone, and loss with " +
            "gain on two qubits, negative (typed: OddHalfOfTheTraceClaim)",
            _ => new OddHalfOfTheTraceWitness(), RequiresN: false),
        new("directsum", "the direct-sum decomposition live: L = L_even ⊕ L_odd by n_XY parity (off-parity block " +
            "exactly 0, sectors 2^(2N−1) each), Π sector map checked column-complete (odd N exchanges, even N " +
            "preserves), sector-restricted palindrome machine-zero, plus the selective-breaking cross as controls " +
            "(T1 breaks the Pi mirror not the wall; a transverse field the wall not the mirror) " +
            "(typed: DirectSumDecompositionClaim)",
            c => new DirectSumDecompositionWitness(c.Parser.HasFlag("N") ? c.N : 3,
                                                   c.Parser.OptionalDouble("gamma") ?? 0.05),
            RequiresN: false, HonorsOptionalN: true),
        new("zeroimmune", "Zero-Sector Immunity, live: a random parity-violating 2-body H gives M ≈ 0 on the " +
            "w=0 ({I,Z}^⊗N) and w=N ({X,Y}^⊗N) Pauli blocks while ‖M‖ > 0 (the non-trivial gate); the classical " +
            "extreme is immune to every 2-body coupling, on the diagonal what M keeps sits in 0<w<N " +
            "(typed: ZeroSectorImmunityClaim)",
            c => new ZeroSectorImmunityWitness(c.Parser.HasFlag("N") ? c.N : 3,
                                               c.Parser.OptionalDouble("gamma") ?? 0.05),
            RequiresN: false, HonorsOptionalN: true),
        new("sharedfield", "the palindrome under a shared field, live: for integer jumps c_μ = Σ_k B_μk Z_k plus one Z_k per site (every " +
            "covariance nonzero) and the XXZ chain the residual is exactly −{Σc†c − σ, ·} with ‖M‖² = 8·4^N·Σ_{k<l} a_kl², " +
            "against the local generator at the shifted rates, a shared field shifts every joint-popcount block by −2κ(p − q)², " +
            "the mean of Σc†c over a block's two popcounts is the claim's σ(p, q), the edge blocks decay at the local rates, " +
            "the popcounts on which Σc†c is one number meet the four-shapes law, the third moment read from L meets the claim's " +
            "closed form, and the far-end modes of a negatively shared field are eigenvectors decaying faster than 2σ in the middle " +
            "(N = 3..5; typed: CorrelatedZDephasingPriceClaim)",
            c => new CorrelatedZDephasingPriceWitness(c.Parser.HasFlag("N") ? c.N : 3),
            RequiresN: false, HonorsOptionalN: true),
        new("catfield", "F168 live: the cat (|0…0⟩ + |1…1⟩)/√2 under Z dephasing, a field at cos φ = 3/5 in the equator plane and a " +
            "coupling commuting with X^⊗N and Σ Z_l (unequal rates, strengths, bonds and anisotropies, a three-body term from N = 3, " +
            "--ring for the ring): its centred odd moments read exactly in the Pauli basis vanish below order 2N + 1, the first is " +
            "(σ/3)(2N+1)!·∏h_l²·sin²(Nφ), one strength for every bit would give another number, and at the field along Y (even N) " +
            "every computed odd moment vanishes (N = 1..5; typed: CatTurnedFieldSelfEncounterClaim)",
            c => new CatTurnedFieldWitness(c.Parser.HasFlag("N") ? c.N : 3, c.Parser.HasFlag("ring")),
            RequiresN: false, HonorsOptionalN: true),
        new("cattwist", "F168 under a twisted coupling live: the cat under Z dephasing, a field at an angle of its own on every bit " +
            "and a hopping with a twist (DM part) on every bond, both at once in the original frame, one bit unwatched (--ring for the " +
            "ring): m_7 = 96·Σγ_l(div j)_l² with j_e = h_a h_b J_e sin(δ_e − (φ_b − φ_a)) at θ = Σφ and, from N = 4, at another phase; " +
            "the angles following the twist leave every odd moment through 2N + 3 zero and give F168's law with Σφ; the same weights on " +
            "each bond's current squared differ; a constant current shows its end sources on the chain and breaks only at m_9 on the " +
            "ring (N = 3..5; typed: CatTwistedCouplingClaim)",
            c => new CatTwistedCouplingWitness(c.Parser.HasFlag("N") ? c.N : 4, c.Parser.HasFlag("ring")),
            RequiresN: false, HonorsOptionalN: true),
        new("cooledbonds", "the cooled bonds live (WHICH_BONDS_PAIR_UNDER_COOLING): a chain and a ring of one class bond, " +
            "2XX − XY + 3YX + YY − 2ZZ, under loss alone, the odd power sums Tr((2L + c)^k) read exactly in integer arithmetic " +
            "(column-major matrix units, no prime): p₁, p₃, p₅ vanish on the chain, p₇ is the closed form " +
            "−7·2¹⁷·4^(N−3)·Δ·S·A·W·(γ₁γ₂ − γ_{N−1}γ_N) and not zero, a profile with equal end products and a bond with A = 0 " +
            "are silent, and on the ring p₁ … p₇ vanish while p₉ does not (N = 3..5, default 4; typed: CooledBondPowerSumsClaim)",
            c => new CooledBondPowerSumsWitness(c.Parser.HasFlag("N") ? c.N : 4),
            RequiresN: false, HonorsOptionalN: true),
        new("thirdmoment", "the thermal third moment live (F137): Tr((2L + c)³) of the generator under cooling and heating, built " +
            "in exact Gaussian integers, against the closed form 12·4^N·(F − 2R), F the squared transverse fields weighted by the summed rates, " +
            "R the term pairs with product ±Z_l weighted by the net rates; the recorded 288, 96, −768 and −384/5 (the last two as written), rows with " +
            "both parts, a constant, " +
            "the nine letters (typed: ThermalThirdMomentClaim)",
            c => new ThermalThirdMomentWitness(),
            RequiresN: false),
        new("fifthmoment", "the thermal fifth moment live (F137): Tr((2L + c)⁵) of the generator under cooling and heating, built " +
            "in exact Gaussian integers, against the closed form 1920·4^N·Σ_triangles Im(loop)·det[(1, 1, 1), γ↓, γ↑], flux times the area of " +
            "the rate triangle; the recorded −656, +656 and −3936, graphs with several triangles, the silent settings (one line of rate points, " +
            "a ring of four), and controls outside the class (typed: FluxAreaFifthMomentClaim)",
            c => new FluxAreaFifthMomentWitness(),
            RequiresN: false),
        new("seventhmoment", "the thermal seventh moment at second order in the rates live (F137, PROOF_TRANSPORT_FORMULA_LOSS_AND_GAIN " +
            "Theorem B): the part of degree two of Tr((2L + c)⁷) as the words with two rate letters, 7·Σ_{p ≤ 2} Tr(B·A^p·B·A^(5−p)), in exact Gaussian " +
            "integers, against the closed form on triangles, a hanging site, rings of four with ZZ and the complete graph on four sites; the " +
            "recorded −44800, −20380416⁄25 and −68239360 (all of degree two), the 430080 and 322560 of degree four, and controls outside the " +
            "class (typed: TransportSeventhMomentClaim)",
            c => new TransportSeventhMomentWitness(),
            RequiresN: false),
        new("seventhfour", "the thermal seventh moment at fourth order in the rates live (F137, PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE " +
            "and the pages beside it, Theorems 1, 2, 4 and 5): the part of degree four of Tr((2L + c)⁷) as the words with four rate letters, seven times five necklaces, in exact " +
            "Gaussian integers, against the sum over the triangles; graphs with one, two and four triangles, the recorded 430080 and 322560, the " +
            "whole seventh trace against the closed forms of degree two and four together, and controls outside the class; with Z fields the " +
            "part cubic in the arrows (Theorem 4) and the frame, and with ZZ that part against the walks on the classes and the closed form on " +
            "any graph, with the fourth trace's piece, and without hops the Kronecker sum's traces against the generator and its part of " +
            "top degree in the arrows against the closed form; and the touch rule at one site of the time circle, the height, a hopping bond's " +
            "two hops and a hanging ZZ's two terms read from the one-site maps against the claim " +
            "(typed: SeventhMomentDegreeFourClaim)",
            c => new SeventhMomentDegreeFourWitness(),
            RequiresN: false),
        new("equaltriangle", "flux reversal on the equal triangle live (F137, PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_PAIRING Theorem 3): the verdict " +
            "read from the rates alone (one ratio, two equal rate points, or broken at the fifth, seventh or ninth trace) against the generator's " +
            "odd traces and its characteristic polynomial, on two triangles with one |t| and one Δ (typed: EqualTrianglePairingClaim)",
            c => new EqualTrianglePairingWitness(),
            RequiresN: false),
        new("touchedges", "the hopping bonds on and beside the triangle, sorted by the hops on each side of the time circle, live " +
            "(F137, PROOF_TOUCH_RULE_EDGES §2): each word read with the long side's g_n from the transport proof's operators and " +
            "couplings on five sites and, where an end stands on the walk, by counting the orders round the circle with the page's " +
            "rule per end and halving (elsewhere the base 1/8), the routes meeting as polynomials in y; entered: κ, the class's " +
            "share of the column, the minus of the word with φ₂, the base 1/8; against the transport proof's fractions and Theorem B's weights 30, 20, " +
            "25, 15, 8; φ₁/2 and φ₂/2 at every y on the edge l–k; the two ends' joint terms, halved back to the touch count where a " +
            "hop stands twice on its side (on the edge l–k with two hops against three after the integral over y); in the terms of " +
            "the detour with the bond nothing halved and +2 from the joint term, and −4 from the word with φ₂, halved; variants of " +
            "the rule that miss: without its halving, without its factor per end, halving wherever a hop stands twice in the whole " +
            "term, read on the edge l–k (typed: TouchRuleEdges beside SeventhMomentDegreeFourClaim)",
            c => new TouchRuleEdgesWitness(),
            RequiresN: false),
        new("conditionedfield", "the conditioned field live (F137): h(X₀ + X₀Z₁) + w·Z₁, site 0 cooled and heated, site 1 cooled " +
            "alone; triangularity on the five integer pieces, the block identities and the converse proven on a 5⁵ grid, the odd coefficients and odd " +
            "sums vanishing on s₀ = γ↓₁, the y¹³ coefficient the law off it, four controls breaking at the fifth (typed: ConditionedFieldPairingClaim)",
            c => new ConditionedFieldPairingWitness(),
            RequiresN: false),
        new("selfmirror", "the conjugate-composite fixed line AS AN OBJECT: Re λ = −σ is fixed by λ ↦ −2σ − conj(λ); only its Im λ = 0 subset at λ = −σ is fixed by linear F1 λ ↦ −2σ − λ. The System bears x/y/z and the Object inherits that frame",
            c => BuildSelfMirrorRoot(c.Parser, c.Parser.HasFlag("N") ? c.N : 4), RequiresN: false, HonorsOptionalN: true),
        new("seedcount", "the endpoint-nullity surplus theorem live: r(0⁺) − r(∞) = N − 1 (odd N) on the (1,2) " +
            "block via the three counting lemmas: (N2) the −2 rung = N−1 paths of N vertices, (FF) nullity(C) " +
            "= the fusion-resonance count, (N1′) the ordering-sector theorem (K₆ = three no-passing sectors " +
            "gauged to −H₃, spec(K₆) = 3×{−(λa+λb+λc)}). SVD nullities + combinatorial counts + the exact-zero " +
            "cross-sector/gauge gates + two-sided nonzero controls, recomputed at inspect time; odd N ≤ 9 " +
            "(typed: SeedExistenceCountingClaim)",
            c => new SeedExistenceCountingWitness(c.Parser.HasFlag("N") ? c.N : 5),
            RequiresN: false, HonorsOptionalN: true),
        new("betaexotic", "the β-exotic excluded exactly at N = 5 and N = 7 (live; N = 9 is certified by the " +
            "gcd certificate's layer identity, simulations/o2b_gcd_certificate.py 9, Python only), both " +
            "R-parities: the certified " +
            "squarefree-layer reading of disc_Λ(F_res) has maximum root multiplicity 2 off q = 0, and a " +
            "Puiseux-3/2 point (the β-exotic) would need 3. Re-runs the D-only certificate at inspect time " +
            "(~0.4 s per parity at N = 5, about a quarter of a minute at N = 7; N = 5 is the default, --N 7 on request) " +
            "and reads MaxDiscMultiplicity + DiscLayersCertified; the one-way lift needs a prime good at BOTH " +
            "ends of the q-axis. Per-N, not a law: N = 9 is read at one prime per sector by this route, not certified, and rests on the Python " +
            "certificate, the all-N scalar s₆ ≠ 0 " +
            "stays open (typed: BetaExoticPerNExclusionClaim)",
            c => new BetaExoticExclusionWitness(c.Parser.HasFlag("N") ? c.N : 5),
            RequiresN: false, HonorsOptionalN: true),
        new("label", "the label layer, typed: the dephasing routes by the letter it holds - the 4^N " +
            "Pauli strings are ONE shared " +
            "eigenbasis of all three letter dissipators with three price lists (rate -2g*n_anti(S,P), the " +
            "disagreement with the held letter alone); the letter swap (basis moves, and the Klein V4's Q_zx, Q_yx " +
            "for Z-X) relocates which " +
            "cells pay, entry-exactly; only the identity rides free under every held letter. The exact core of " +
            "docs/quantum LABELS_TRANSLATED s2 and DEPHASING_TRANSLATED s4: even the environment routes by a " +
            "label (typed: HeldLetterRoutingClaim)",
            c => new HeldLetterRoutingWitness(c.Parser.HasFlag("N") ? c.N : 3,
                                                 c.Parser.OptionalDouble("gamma") ?? 0.05),
            RequiresN: false, HonorsOptionalN: true),
        new("sodium", "F167, the spin-3/2 nucleus and its two mirrors, live: the 16 × 16 quadrupolar-relaxation generator built " +
            "from the spin matrices, exact over ℚ(i) (the √3 of I_± factored out of every T₂,ₘ, the splitting taken as the integer " +
            "q = ω_Q·√6/2), recomputing at inspect time the five Dirac matrices (ZZ, ZX, ZY, XI, YI; the control spins 1, 2, 5/2 break " +
            "the algebra), the one map S(X) = Γ₀·Xᵀ with S·L·S⁻¹ = −L + 2·L_{J₀} − 6(J₁ + J₂) beside two controls that break it, the " +
            "dark and bright sectors paired about −3(J₁ + J₂) and −3(J₀ + J₁ + J₂), and the global-centre theorem at fixed exact points " +
            "and at the user point by F158's two kernel ranks and by the characteristic polynomial; the handshake with NMR; and the " +
            "bright pairs' exceptional point (the satellites and the double quantum each a 2 × 2 Jordan block, at 2q = 3J₂ and at " +
            "2q = 3J₁ respectively with the density non-zero, by exact ranks beside a scalar control, and the satellite signal around " +
            "it in the rates a measurement reads); and the dynamic frequency shift (both mirrors and the exceptional point kept, " +
            "the global centre in the shifted frame); and a spin-lock (the central-transition part keeps both mirrors, the whole field breaks them at generic rates, read at points by the verifier); and the irreducible tensors in strings (ten eigenoperators, six turned between two string classes, the one map on the tensors); and the numerical-range bound beyond the mirrors; and, as a child that does not depend on the options, the experiment in strings (preparation, pulses, phase cycle and receiver in Souza et al.'s bits, a pool label beside them, fifteen exact gates over ℚ(ζ₂₄) and, for a cycle's selection rule, ℤ[ζ_n]; the thirteenth is One Sodium Pool or More's coefficient count of one pool's two triple quanta, their ratio 4/3 for ideal pulses, one pathway each, the fourteenth its cycle PC2 as two scans, the fifteenth, at its own points and over the subfield ℚ(i), the two maps, the label-summed state, one dark coherence's 2 × 2, at eleven points the bright order blocks' and the populations' verdicts and at four points the third map of a spin whose surroundings depend on the pool). Optional integers --J0 --J1 --J2 " +
            "--q --omega (defaults 1, 2, 3, 1, 1) (typed: Spin32QuadrupolarMirrorsClaim; experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md)",
            c => new SodiumTwoMirrorsWitness(
                c.Parser.HasFlag("J0") ? c.Parser.RequireInt("J0") : 1,
                c.Parser.HasFlag("J1") ? c.Parser.RequireInt("J1") : 2,
                c.Parser.HasFlag("J2") ? c.Parser.RequireInt("J2") : 3,
                c.Parser.HasFlag("q") ? c.Parser.RequireInt("q") : 1,
                c.Parser.HasFlag("omega") ? c.Parser.RequireInt("omega") : 1),
            RequiresN: false),
        new("sodiumchain", "F167, the sodium chain, live: at two nuclei the 256 × 256 generator exact over ℚ(i), the coupling read from " +
            "the spin-3/2 matrices (22 dipolar strings, the eight √3 ones exactly those anticommuting with Q = ZZ₁ZZ₂), recomputing at " +
            "inspect time the lemma S·L(J₀)·S⁻¹ = −L(−J₀) − 6Σ(J₁ + J₂) for the Ising coupling and both truncations (the √3 strings at a " +
            "rational stand-in c breaking it), the ladder (every bright-set block palindromic about its own rung and no neighbour, the " +
            "equal truncation moving brightness), the explicit sharp spaces E₁ and E₂ built from strings and gated against every " +
            "parameter piece of L, a shared gradient (the price identity with an operator price, the conserved sign pattern and what " +
            "breaks it), the resonance q = d where U₁ ≠ K₁, the parameter-free steps of the proof that K₂ = U₂ (and, for the pairing " +
            "where J₁ = J₂ = 0, that the dissipator is then the rung on every cell), " +
            "the full coupling's global break at J₀ = 0 at √3 itself (a diagonal similarity makes " +
            "the generator rational) by F158's two kernel dimensions and by the characteristic polynomial, and as readings the exact " +
            "dimensions of the sharp subspaces K_m and U_m; the same generator built a second way, cell by cell through Core's " +
            "CoupledSpinCells as the Ising and top-orders children below build it, meeting it in every entry after a diagonal similarity (the top-orders " +
            "child's builder at the Ising coupling, both truncations and the full coupling, the Ising child's from Z strings at the " +
            "Ising coupling); and, as three children that do not depend on the options, acting on the cells one at a time through " +
            "CoupledSpinCells, the sections of the chain's pages \"The Ising coupling: one 2 × 2 for each bit\" " +
            "(on every cell at one to three nuclei) and \"The top coherence orders: one hole\" (on seven graphs from two to six nuclei " +
            "and three of spins ½), both also at unequal up and down rates (the one-bit form at one to three nuclei, the hole on " +
            "three graphs), and \"Unequal up and down rates\" (the mirror on every cell at one and two nuclei: the price an operator " +
            "of the levels' escape rates; the same map as S·L·S⁻¹ = −L_H − D(−J₀; r̃)† − c, read for Z strings, r̃ the exchanged rates; F137's S_XY bringing the rates back with J₀ and " +
            "the offsets reversed; and the transpose after S_XY with J₀ reversed and H kept, for Z strings of odd length; with two children, " +
            "the turns about Z on single bits and the sharp subspaces under the full coupling at zero splitting at two nuclei, exactly over ℚ(i)). " +
            "Optional integers --J0 --J1 --J2 --d --c (defaults 6, 4, 2, 4, 1) " +
            "(typed: SodiumChainMirrorLadderClaim; experiments/nmr/THE_SODIUM_CHAIN.md)",
            c => new SodiumChainWitness(
                c.Parser.HasFlag("J0") ? c.Parser.RequireInt("J0") : 6,
                c.Parser.HasFlag("J1") ? c.Parser.RequireInt("J1") : 4,
                c.Parser.HasFlag("J2") ? c.Parser.RequireInt("J2") : 2,
                c.Parser.HasFlag("d") ? c.Parser.RequireInt("d") : 4,
                c.Parser.HasFlag("c") ? c.Parser.RequireInt("c") : 1),
            RequiresN: false),
        new("clockmirror", "F172, the clock mirror, live: N sites of d levels under the clock jumps {Z, Z†} or the lone jump Z, every mirror " +
            "identity read exactly in ℤ[ζ_m] on every matrix unit (no primes, no norm bound): the hidden qubit (X^{d/2} Z X^{−d/2} = −Z; at " +
            "d = 3, 5, 7 no shift does it), the pair's one-sided element ρ ↦ Uρ onto −L† − 4Nγ at a Hermitian H that is not real (a clock " +
            "field breaks it), its transpose mirror ρ ↦ ρᵀU onto −L − 4Nγ, the far end widened to UΔ, the lone jump's four routes with the " +
            "routes that do not reach each Hamiltonian as controls, and the reduction ℒ_U L(H, Z) ℒ_U⁻¹ = −L(−H, Z) − 2Nγ. Optional " +
            "integers --d (even, 4 to 8, default 4), --N (default 2, d^N ≤ 64), --gamma (default 1) " +
            "(typed: QuditClockMirrorClaim; docs/proofs/PROOF_QUDIT_CLOCK_MIRROR.md)",
            c => new QuditClockMirrorWitness(
                c.Parser.HasFlag("d") ? c.Parser.RequireInt("d") : 4,
                c.Parser.HasFlag("N") ? c.N : 2,
                c.Parser.HasFlag("gamma") ? c.Parser.RequireInt("gamma") : 1),
            RequiresN: false, HonorsOptionalN: true),
        new("signedbalance", "F173, the signed balance of the flip masks, live: under Z dephasing on every site, where every flip set carries " +
            "one Pauli string, the claim's GF(2) readings on masks and signs, and, where a flip set carries several strings, in Gaussian integers on its ratio and read set (the balance at one N, two templates on the chain with " +
            "N* = max(w₁ + deg q₂, w₂ + deg q₁), any number on the chain by Theorem B′ off a basis of the relations reduced for the widths, one template on the ring with v_(1+x)(m) ≥ 2^(v₂(N)), any number on the ring by Theorem D, several strings per flip set with a character ratio by Theorem E and one " +
            "flip shape on the ring by its Corollary E2, two on the chain by Corollary E3 and any number by E3′) " +
            "held against Theorem 2 of the complement connection walked on the bitstrings, family by family, Theorems D and B′ also against the " +
            "balance, and Theorem H at random rates (the far edge's second-order generator against the weighted code distance, both " +
            "generators' kernels against Theorem 2's counts, the convolutional code's trellis against the enumeration, Corollary H1's two bounds, Corollary H2's cycle bound, Corollary H3's hop reading, Corollary E2 read over N), beside thirty controls that must disagree. Optional " +
            "integer --ring (the largest ring read, 5 to 12, default 10) " +
            "(typed: SignedMaskBalanceClaim; docs/proofs/PROOF_SIGNED_MASK_BALANCE.md)",
            c => new SignedMaskBalanceWitness(c.Parser.HasFlag("ring") ? c.Parser.RequireInt("ring") : 10),
            RequiresN: false),
        new("torusbalance", "Theorems F and G of F173, live: templates at every translate of the L × M torus, one Pauli string per flip set, Z " +
            "dephasing on every site, read on the 2-part T₁ × T₂ of the translations (T₁ = 2^(v₂(L)), T₂ = 2^(v₂(M))): the torus breaks exactly when " +
            "a relation among the folded masks and their translates on T₁ × T₂ uses an odd number of negative strings, that is when the " +
            "signs are no linear function of the folded masks modulo the differences of their translates; held against Theorem 2 walked on the bitstrings to " +
            "4 × 4, against the balance on the whole torus to 64 sites, against Theorem D on the L × 1 torus and on the tori of odd L; the staircase of the pairing 2-parts and its corners, one " +
            "template's corners against the exponents of its mask coarsened to bit lengths, two templates by divisibility in GF(2)[ℤ_T₁ × ℤ_T₂], the size bound " +
            "L ≥ 2w_x − 1, M ≥ 2w_y − 1 (w_x, w_y the templates' largest extents), the corner bound through the colength of the masks' ideal, " +
            "the honeycomb and the kagome lattice, beside six controls that must disagree; and Theorem G, two templates on the open L × M patch, " +
            "breaking exactly on the quadrant read off the gcd of their masks in GF(2)[x, y], against Theorem 2 to 12 sites and the balance to 8 × 8, " +
            "and any number on the patch at each height for every length at once by the falling sets of admitted column states and off a reduced basis of vector masks, " +
            "and whether the patch breaks at some size, the staircase having no corner, read on one small torus past the order of the masks' gcd at x = y = 1 plus the colength of the quotients, with the colouring it builds from " +
            "binomials C(p, a)·C(q, b) mod 2 balancing every placement, beside seven controls that must disagree, two for the quadrant, two for the threshold and three for the one torus (typed: SignedMaskBalanceClaim; docs/proofs/PROOF_SIGNED_MASK_BALANCE_TORUS_AND_PATCH.md)",
            c => new TorusMaskBalanceWitness(),
            RequiresN: false),
        new("planarhopping", "Theorem 8 of the complement connection, live: hopping bonds J(XX + YY) + D(XY − YX) on any graph, a " +
            "diagonal part unchanged under flipping every bit, one-site fields a·X + b·Y + c·Z, Z dephasing on every site; the rule (no Z " +
            "part on any site, and every cycle of H's block on the states with at most one excitation a real product of entries, that is, " +
            "one rotation about Z per site making the hopping and field terms real) held against Theorem 2 walked on the bitstrings on " +
            "random rows, rows built from a gauge, rows with repeated and cancelling terms, the uniform twisted rings and pure DM on " +
            "named graphs, beside three controls that must disagree " +
            "(typed: PalindromeComplementConnectionClaim; docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md)",
            c => new PlanarHoppingWitness(),
            RequiresN: false),
        new("twobytwo", "the one closed 2 × 2 behind many exceptional points (docs/THE_DOUBLE_ROOT.md, One 2 × 2 in many settings), live: "
            + "every row at a point with integer entries on its exceptional point and one step off it, exact over ℚ(i) through the claim's law (d = 0 and "
            + "M₀ ≠ 0, one Jordan block; companion rows marked as readings that cannot fail), self-orthogonality following the writing, "
            + "diag(1, i) carrying the ring's (1, −1) into (1, i), and F155's dimer with a size-3 block in its no-jump generator "
            + "(typed: TwoByTwoExceptionalPointClaim)",
            _ => new TwoByTwoExceptionalPointWitness(), RequiresN: false),
        new("locality", "THE MIRROR'S LOCALITY BOUND (experiments/mirror/THE_CUBE_SITE_BY_SITE.md finding 1, the Z corner; claim " +
            "MirrorLocalityBoundClaim): under thermal baths Z⊗N sits at −c for every H commuting with Z⊗N, an element of " +
            "the shape −L − c carries it onto the steady state's line, so the element's operator Schmidt rank across any " +
            "cut is at least the steady state's. Built exactly: integer generator in the Pauli basis, steady state over ℚ " +
            "(CRT + rational reconstruction, verified L·ρ = 0), rank over ℚ; two controls (one temperature, no hop). " +
            "Args: --N (2..4, default 2), --down 3,2 --up 1,1 (integer rates per site), --J 1, --delta 0, --cut 1 (integers)",
            c => BuildLocalityRoot(c.Parser, c.Parser.HasFlag("N") ? c.N : 2),
            RequiresN: false, HonorsOptionalN: true),
        new("leastrank", "THE LEAST SCHMIDT RANK OF A THERMAL ELEMENT ON TWO SITES (experiments/mirror/THE_CUBE_SITE_BY_SITE.md finding 1; " +
            "claim MirrorLocalityBoundClaim, its node 'the least rank at two sites'): at γ↓ = (3, 2), γ↑ = (1, 1), J = 1, rank 4 " +
            "excluded exactly for the elements keeping the coherence order (without ZZ and with ZZ at Δ = 1) and for those reversing it " +
            "(without ZZ; with ZZ none reverses it, a resultant over ℤ[i]). Each chart: Buchberger over GF(p) with a trace, then the " +
            "trace's route to the constant replayed exactly over ℚ(i), an ideal combination giving a nonzero constant; one control at " +
            "one temperature. No arguments; the rate point is the documented one. Takes minutes (every chart decided when built)",
            _ => new ThermalElementLeastRankWitness(), RequiresN: false),
        new("world", "the whole Object Manager: every root, the typed claims, the hardware confirmations, the open-arcs ledger, and the glossary (try --root glossary first if the language is new)",
            BuildWorldRoot, DefaultDepth: 2, RequiresN: false),
    };

    /// <summary>The world root: one tree over the entire Object Manager. The "roots" group lists
    /// every catalog entry (lazily, so a shallow render fires no heavy factory), then the typed
    /// claim registry grouped by tier, then the hardware confirmations. Default render depth 2
    /// (see <see cref="Catalog"/>) keeps a bare <c>--root world</c> to section headers only.
    /// </summary>
    private static IInspectable BuildWorldRoot(InspectRootContext ctx)
    {
        var registry = KnowledgeRegistryFactory.BuildDefault();

        var rootNodes = Catalog
            .Where(e => e.Name != "world")
            .Select(e => (IInspectable)new LazyInspectableNode(
                e.Name, e.Description, () => e.Factory(ctx)))
            .ToArray();
        var rootsGroup = new InspectableNode(
            displayName: "roots",
            summary: $"{rootNodes.Length} inspect root(s)",
            children: rootNodes);

        var claimsNode = ClaimRegistryInspectableNode.Build(registry);
        var confirmationsNode = ConfirmationsInspectableNode.Build();
        var arcsNode = OpenArcsInspectableNode.Build();

        return new InspectableNode(
            displayName: "world",
            summary: $"{rootNodes.Length} roots, {registry.Count} claims, " +
                     $"{ConfirmationsRegistry.All.Count} confirmations, " +
                     $"{OpenArcsRegistry.OpenCount} open arcs " +
                     $"({OpenArcsRegistry.LiveCount} live, {OpenArcsRegistry.ParkedCount} parked)",
            children: new[] { (IInspectable)rootsGroup, claimsNode, confirmationsNode, arcsNode });
    }
}
