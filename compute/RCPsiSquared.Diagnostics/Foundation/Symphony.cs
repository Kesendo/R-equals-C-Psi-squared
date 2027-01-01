using System;
using System.Collections.Generic;
using System.Globalization;
using System.Linq;
using System.Numerics;
using MathNet.Numerics.LinearAlgebra;
using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Pauli;
using RCPsiSquared.Core.States;
using ComplexMatrix = MathNet.Numerics.LinearAlgebra.Matrix<System.Numerics.Complex>;
using ComplexVector = MathNet.Numerics.LinearAlgebra.Vector<System.Numerics.Complex>;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The zoom-out, the first movement: ONE open quantum system, ONE time evolution, every
/// applicable lens reading the SAME trajectory on a SHARED timeline, plus a cross-lens event axis
/// so the interplay (das Zusammenspiel) becomes visible instead of 122 separate maximum-zoom windows.
///
/// <para>Where the Object Manager's other roots each catalog one zoom, the Symphony catalogs the
/// <i>zoom-out</i>: it builds the chain's Liouvillian L = −i[H, ·] + Σ_l γ_l(Z_l ρ Z_l − ρ) once,
/// eigendecomposes it once, and unrolls the chosen initial state's density matrix ρ(t) over the
/// time grid exactly once. The lenses do not each re-evolve; they all read the one
/// <see cref="States"/> list. The mathematical license is reflections/ON_THE_ONE_DIAGONAL.md: the
/// rates, the mirror, and the verdict are one diagonal read three ways, so it is honest to hold one
/// trajectory and let every reading take its slice of it.</para>
///
/// <para><b>The lenses wired in this first movement</b> (each a child node, all over the one ρ(t)):
/// <list type="bullet">
///   <item><b>palindrome</b> — the spectrum's paired structure (F1), read off the same
///         <see cref="CarrierVectorPortfolio"/> decomposition <see cref="MirrorSystem"/> uses:
///         every decay rate r pairs with 2σ − r.</item>
///   <item><b>quarter (CΨ)</b> — CΨ(t) = purity × normalized coherence along the trajectory
///         (C = Tr(ρ²) = Σ|ρ_ij|², Ψ = ℓ₁-coherence/(d−1), the repo's canonical convention where
///         Bell+ has CΨ(0) = 1/3); curve payload, ¼-crossing times.</item>
///   <item><b>dose (K)</b> — the dimensionless dose K = γ·t along the same grid; the dose of the
///         final-stay-below crossing is K at the finite window's last downward ¼ crossing whose suffix stays below.</item>
///   <item><b>light</b> — the state's light content over time, the purity-weighted mean
///         popcount(i⊕j) over the coherences |i⟩⟨j| (popcount(i⊕j) = the number of sites where ket
///         and bra differ = the Absorption-Theorem light channel); curve payload.</item>
/// </list></para>
///
/// <para><b>events</b> is the point of the movement: the cross-lens axis, every detected event from
/// every lens merged and sorted on the one timeline (a ¼ crossing, K reaching a milestone, a light
/// extremum), so coincidences between lenses show up as adjacency on a single axis.</para>
///
/// <para>Diagnostic scale: the full dense d²×d² Liouvillian is materialised and eigendecomposed, so
/// N is capped at <see cref="MaxN"/> (= 6, d² = 4096). More instruments (more lenses) can join later as
/// further child nodes reading the same <see cref="States"/>; the engine is built to hand the one
/// trajectory to all of them.</para></summary>
public sealed class Symphony : IInspectable
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    /// <summary>The largest N the dense d²×d² Liouvillian eigendecomposition will run (d²=4096 at N=6,
    /// for the benzene C6 ring; the dense eig is heavier there but runs. N=5 is d²=1024).</summary>
    public const int MaxN = 6;

    public int N { get; }
    public double J { get; }
    public double Gamma { get; }
    public HamiltonianType HType { get; }
    public TopologyKind Topology { get; }
    public InitialStateKind InitialState { get; }

    /// <summary>The two sites the local-CΨ lens reduces ρ(t) onto (0-indexed, site 0 = MSB).
    /// Default (0,1) is Bell+'s carrier pair, where the lens reproduces F25 at N=2.</summary>
    public (int Site1, int Site2) CarrierPair { get; }

    public double TMax { get; }
    public int TPoints { get; }

    /// <summary>The painters' movement: if set, Symphony plays the piece a second (defected) and a
    /// guard third (δJ/2) time on a single-bond J-defect at this bond index, and wires the PTF lenses.
    /// Null = no movement, Symphony unchanged.</summary>
    public int? DefectBond { get; }

    /// <summary>The defect strength δJ (added to J on the defect bond) for the painters' movement.</summary>
    public double DeltaJ { get; }

    /// <summary>The clock movement: if set, the Symphony plays the piece a second time at r× the tempo
    /// (every dimensionful coupling ×r, the window ÷r, the same K-grid) and certifies every dimensionless
    /// lens is a pure (Q,K)-observable. Null = no clock movement.</summary>
    public double? TempoRatio { get; }

    /// <summary>The seam movement (movement 4): if true, the Symphony grows "movement: the seam",
    /// the calibration topology — the dimensionful anchors recover (γ₀, J) and the over-determination
    /// gate certifies they reconcile through Q. Spectrum-only; no second evolution. Default false.</summary>
    public bool Calibrate { get; }

    /// <summary>The lab-unit label for the seam movement's chain-collapse output (the external clock
    /// the synthetic peg is read against). Default "model-unit".</summary>
    public string LabUnit { get; }

    /// <summary>Hilbert dimension 2^N.</summary>
    public int Dim => 1 << N;

    /// <summary>σ = N·γ, the total dephasing and the palindrome centre.</summary>
    public double Sigma => N * Gamma;

    public Symphony(
        int n = 3,
        double j = 1.0,
        double gamma = 0.1,
        HamiltonianType hType = HamiltonianType.XY,
        TopologyKind topology = TopologyKind.Chain,
        InitialStateKind initialState = InitialStateKind.BellPair,
        double tMax = double.NaN,
        int tPoints = 60,
        int? defectBond = null,
        double deltaJ = 0.02,
        (int Site1, int Site2)? carrierPair = null,
        double? tempoRatio = null,
        bool calibrate = false,
        string? labUnit = null)
    {
        if (n < 2 || n > MaxN)
            throw new ArgumentOutOfRangeException(nameof(n),
                $"Symphony needs N in 2..{MaxN} (dense d²×d² Liouvillian eigendecomposition); got {n}");
        if (gamma <= 0) throw new ArgumentOutOfRangeException(nameof(gamma), $"gamma must be positive; got {gamma}");
        if (tPoints < 2) throw new ArgumentOutOfRangeException(nameof(tPoints), $"t-points must be >= 2; got {tPoints}");

        N = n;
        J = j;
        Gamma = gamma;
        HType = hType;
        Topology = topology;
        InitialState = initialState;
        TPoints = tPoints;
        // Default window: long enough that the slow (carrier 4γ) coherence decays well past ¼ —
        // 1/γ is several carrier times; runs in milliseconds at these N.
        TMax = double.IsNaN(tMax) ? 1.0 / gamma : tMax;
        if (TMax <= 0) throw new ArgumentOutOfRangeException(nameof(tMax), $"t-max must be positive; got {TMax}");

        DefectBond = defectBond;
        DeltaJ = deltaJ;

        var pair = carrierPair ?? (0, 1);
        if (pair.Site1 < 0 || pair.Site1 >= N || pair.Site2 < 0 || pair.Site2 >= N)
            throw new ArgumentOutOfRangeException(nameof(carrierPair),
                $"carrier pair sites must be in [0, {N - 1}]; got ({pair.Site1}, {pair.Site2})");
        if (pair.Site1 == pair.Site2)
            throw new ArgumentException(
                $"carrier pair sites must be distinct; got ({pair.Site1}, {pair.Site2})", nameof(carrierPair));
        CarrierPair = pair;

        if (tempoRatio is { } tr && tr <= 0.0)
            throw new ArgumentOutOfRangeException(nameof(tempoRatio), $"tempo ratio must be positive; got {tr}");
        TempoRatio = tempoRatio;

        Calibrate = calibrate;
        LabUnit = string.IsNullOrWhiteSpace(labUnit) ? "model-unit" : labUnit;
    }

    // ---- The one evolution, computed once, shared by all lenses ----

    private double[]? _tGrid;
    private ComplexMatrix[]? _states;     // ρ(t) at each grid point, vec convention ρ[a,b] = vec[a*d+b]
    private Complex[]? _lambdaA;          // L_A eigenvalues, kept for the global clock (Takt + ω_mem)
    private int _evolveCount;             // how many times the trajectory was actually built (must stay 1)

    /// <summary>The L_A (clean) Liouvillian eigenvalues, available after the one evolution; the global
    /// clock (Takt gap, ω_mem) is read off these by the painters' movement.</summary>
    public IReadOnlyList<Complex> LiouvillianEigenvalues { get { EnsureEvolved(); return _lambdaA!; } }

    /// <summary>The global clock from the shared L spectrum (the inside-visible time): Takt gap = the
    /// slowest nonzero decay rate (min over rate = −Re λ above tol), ω_mem = max |Im λ| among the modes
    /// at the gap. τ = 1/gap is the longest breath. γ = 0 ⟹ the clock is stopped (0, 0).</summary>
    public (double Gap, double Omega) Clock
    {
        get
        {
            EnsureEvolved();
            return EigenvalueClockExtraction.ExtractClockFromSpectrum(_lambdaA!);
        }
    }

    /// <summary>Grid-resolution fitness for the envelope lenses, from the shared L spectrum:
    /// ω = max |Im λ| (fastest coherent oscillation), samples per oscillation 2π/(ωΔt), and the
    /// conservative peak-clip floor ½·(ωΔt)²·peakScale (the raw peak-height clip; with parabolic
    /// apex the true residual is far smaller, so this over-estimates — a safe floor to surface).
    /// ω ≈ 0 (pure dephasing) ⟹ SamplesPerOscillation = +∞ and PeakClipFloor = 0.</summary>
    public (double Omega, double SamplesPerOscillation, double PeakClipFloor) GridFitness(double peakScale)
    {
        EnsureEvolved();
        double omega = 0.0;
        foreach (var e in _lambdaA!) omega = Math.Max(omega, Math.Abs(e.Imaginary));
        double dt = TPoints > 1 ? TMax / (TPoints - 1) : TMax;
        double wdt = omega * dt;
        double samples = wdt > 1e-12 ? 2.0 * Math.PI / wdt : double.PositiveInfinity;
        double floor = 0.5 * wdt * wdt * peakScale;
        return (omega, samples, floor);
    }

    /// <summary>The shared timeline: t = 0, …, TMax in <see cref="TPoints"/> equal steps.</summary>
    public IReadOnlyList<double> TimeGrid { get { EnsureEvolved(); return _tGrid!; } }

    /// <summary>The one trajectory: ρ(t) at every grid point, built once and handed to every lens.</summary>
    public IReadOnlyList<ComplexMatrix> States { get { EnsureEvolved(); return _states!; } }

    /// <summary>How many times the trajectory was built. A test guards this stays exactly 1, no matter
    /// how many lenses or how often their summaries are read: ONE evolution, many lenses.</summary>
    public int EvolveCount => _evolveCount;

    private void EnsureEvolved()
    {
        if (_states is not null) return;

        var chain = new ChainSystem(N, J, Gamma, HType, Topology);
        var H = chain.BuildHamiltonian();
        var gammas = Enumerable.Repeat(Gamma, N).ToArray();
        var L = PauliDephasingDissipator.BuildZ(H, gammas);   // d²×d² superoperator, vec[a*d+b] = ρ[a,b]

        int d = Dim;
        int dim2 = d * d;

        // vec(ρ(t)) = R · exp(Λ t) · R⁻¹ · vec(ρ(0)). One eigendecomposition, of the blocks the start
        // touches, then a mat-vec per step.
        var rho0 = BuildInitialState(d);
        var vec0 = ComplexVector.Build.Dense(dim2);
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++)
                vec0[a * d + b] = rho0[a, b];
        var evolution = new LiouvillianEvolution(L, vec0);

        var tGrid = new double[TPoints];
        for (int i = 0; i < TPoints; i++) tGrid[i] = TMax * i / (TPoints - 1);

        var states = new ComplexMatrix[TPoints];
        for (int s = 0; s < TPoints; s++)
        {
            var vecT = evolution.At(tGrid[s]);
            var rhoT = Matrix<Complex>.Build.Dense(d, d);
            for (int a = 0; a < d; a++)
                for (int b = 0; b < d; b++)
                    rhoT[a, b] = vecT[a * d + b];
            states[s] = rhoT;
        }

        _tGrid = tGrid;
        _states = states;
        _lambdaA = evolution.Eigenvalues();
        _evolveCount++;
    }

    /// <summary>The chosen initial density matrix ρ(0). Bell+ is embedded on sites (0,1) with the
    /// remaining sites in |0⟩: it is the repo's hardware-confirmed ¼-crossing carrier (F25, CΨ(0)=1/3)
    /// and at N=2 reproduces the F25 closed form CΨ(t)=f(1+f²)/6, f=e^{−4γt} exactly. SingleExcitation
    /// is |10…0⟩, one excitation on site 0.</summary>
    public ComplexMatrix BuildInitialState(int d)
    {
        var psi = ComplexVector.Build.Dense(d);
        switch (InitialState)
        {
            case InitialStateKind.SingleExcitation:
                // |10…0⟩: site 0 excited (most-significant bit), rest |0⟩.
                psi[1 << (N - 1)] = Complex.One;
                break;
            case InitialStateKind.BondingMode:
            {
                // ψ₁ = Σ_l sin(π(l+1)/(N+1)) |1_l⟩: the delocalized single-excitation sine mode
                // (the F67 receiver state). The canonical carrier of the PTF painter protocol. From a
                // start at the centre of seven sites all painters hurry or linger together when the end bond
                // changes by a tenth (hypotheses/PERSPECTIVAL_TIME_FIELD.md, "Where it degrades"). That page paints
                // (|vac⟩ + |ψ_k⟩)/√2; here ψ₁ stands without the vacuum, so no site has a lit part. Bell+ on
                // sites 0,1 rescales per site like the bonding mode, and the per-site guard passes both
                // (the retired arc ptf_bonding_class_guard).
                double norm = 0.0;
                for (int l = 0; l < N; l++)
                {
                    double a = Math.Sin(Math.PI * (l + 1) / (N + 1));
                    psi[1 << (N - 1 - l)] = a;
                    norm += a * a;
                }
                norm = Math.Sqrt(norm);
                for (int l = 0; l < N; l++)
                    psi[1 << (N - 1 - l)] /= norm;
                break;
            }
            case InitialStateKind.BellPair:
            default:
                // (|00…0⟩ + |11 0…0⟩)/√2: Bell+ on sites 0,1 (the two most-significant bits), rest |0⟩.
                double amp = 1.0 / Math.Sqrt(2.0);
                int both = (1 << (N - 1)) | (1 << (N - 2));
                psi[0] = amp;
                psi[both] = amp;
                break;
        }
        var rho = Matrix<Complex>.Build.Dense(d, d);
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++)
                rho[a, b] = psi[a] * Complex.Conjugate(psi[b]);
        return rho;
    }

    // ---- Lens primitives over the one trajectory ----

    /// <summary>Purity C = Tr(ρ²) = Σ_ij |ρ_ij|² of a density matrix.</summary>
    public static double Purity(ComplexMatrix rho)
    {
        double sum = 0.0;
        for (int i = 0; i < rho.RowCount; i++)
            for (int j = 0; j < rho.ColumnCount; j++)
            {
                double m = rho[i, j].Magnitude;
                sum += m * m;
            }
        return sum;
    }

    /// <summary>Normalized ℓ₁ coherence Ψ = (Σ_{i≠j} |ρ_ij|) / (d−1). Bell+ gives Ψ = 1/3 at d=4.</summary>
    public static double NormalizedCoherence(ComplexMatrix rho)
    {
        int d = rho.RowCount;
        if (d <= 1) return 0.0;
        double l1 = 0.0;
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
                if (i != j) l1 += rho[i, j].Magnitude;
        return l1 / (d - 1);
    }

    /// <summary>CΨ = purity × normalized coherence (the repo convention: Bell+ → 1/3).</summary>
    public static double Cpsi(ComplexMatrix rho) => Purity(rho) * NormalizedCoherence(rho);

    /// <summary>The local CΨ: the canonical <see cref="Cpsi"/> of the reduced 2-site density matrix on
    /// the <see cref="CarrierPair"/>. At N=2 with the default pair this equals the global CΨ exactly
    /// (the partial trace keeps both qubits), reproducing F25; for N≥3 it reads the coherence where it
    /// sits — in the carrier pair — so its quarter crossing stays visible where the global /(d−1) normalization
    /// has pushed CΨ(0) below ¼.</summary>
    public double LocalCpsi(ComplexMatrix rho)
        => Cpsi(PartialTrace.Of(rho, N, new[] { CarrierPair.Site1, CarrierPair.Site2 }));

    /// <summary>The light content of ρ: the purity-weighted mean light over the coherences, where the
    /// light of |i⟩⟨j| is popcount(i⊕j), the number of sites where ket and bra differ (the
    /// Absorption-Theorem light channel; the diagonal i=j carries light 0). Returns
    /// Σ_ij popcount(i⊕j)·|ρ_ij|² / Σ_ij |ρ_ij|² — a number in [0, N], the average number of lit
    /// sites the state's weight sits on. We picked this purity-weighted coherence light (not a
    /// per-site ⟨X/Y⟩) because it reads straight off the same ρ(t) the other lenses use, with only a
    /// popcount.</summary>
    public static double LightContent(ComplexMatrix rho)
    {
        int d = rho.RowCount;
        double weighted = 0.0, total = 0.0;
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
            {
                double m = rho[i, j].Magnitude;
                double w = m * m;
                total += w;
                weighted += w * System.Numerics.BitOperations.PopCount((uint)(i ^ j));
            }
        return total > 0 ? weighted / total : 0.0;
    }

    private double[]? _cpsi, _light, _dose, _localCpsi;

    private void EnsureLenses()
    {
        if (_cpsi is not null) return;
        EnsureEvolved();
        int n = _states!.Length;
        _cpsi = new double[n];
        _light = new double[n];
        _dose = new double[n];
        _localCpsi = new double[n];
        for (int s = 0; s < n; s++)
        {
            _cpsi[s] = Cpsi(_states[s]);
            _light[s] = LightContent(_states[s]);
            _dose[s] = Gamma * _tGrid![s];
            _localCpsi[s] = LocalCpsi(_states[s]);
        }
    }

    /// <summary>The first time CΨ(t) actually crosses ¼ (a downward/upward sign change, interpolated),
    /// and the dose K = γ·t there; null if it never crosses within the window. A state that starts
    /// already below ¼ (e.g. Bell+ at N≥3, where the global Ψ-normalization /(d−1) puts CΨ(0)=1/(d−1)<¼)
    /// has NO crossing, and this honestly returns null rather than the t=0 grid point.</summary>
    public (double Time, double Dose)? FirstQuarterCrossing(double threshold = 0.25)
    {
        var crossings = QuarterCrossingTimes(threshold);
        if (crossings.Count == 0) return null;
        double t = crossings[0];
        return (t, Gamma * t);
    }

    // ---- IInspectable: the score, the lenses, the events ----

    public string DisplayName =>
        $"Symphony (N={N}, {HType}, {Topology}, J={J.ToString("0.###", Inv)}, γ={Gamma.ToString("0.###", Inv)}, " +
        $"{InitialState}, t∈[0,{TMax.ToString("0.##", Inv)}], {TPoints} pts)";

    public string Summary
    {
        get
        {
            EnsureLenses();
            int lenses = 5;
            var events = BuildEvents();
            var cross = FirstQuarterCrossing();
            string crossClause = cross is { } c
                ? $"; first ¼ crossing at t={c.Time.ToString("0.###", Inv)} (K={c.Dose.ToString("0.####", Inv)})"
                : "";
            string movementClause = DefectBond is { } b
                ? $"; + the painters' movement (bond {b}, δJ={DeltaJ.ToString("0.###", Inv)})"
                : "";
            return $"one evolution (N={N}, J={J.ToString("0.###", Inv)}, γ={Gamma.ToString("0.###", Inv)}, " +
                   $"t∈[0,{TMax.ToString("0.##", Inv)}]); {lenses} lenses on one timeline; {events.Count} events" +
                   crossClause + movementClause + ".";
        }
    }

    public IEnumerable<IInspectable> Children
    {
        get
        {
            EnsureLenses();
            yield return ScoreNode();
            yield return PalindromeLens();
            yield return QuarterLens();
            yield return LocalQuarterLens();
            yield return DoseLens();
            yield return LightLens();
            yield return ClockNode();
            if (DefectBond is not null)
                yield return Painters();
            if (TempoRatio is not null)
                yield return TempoCertification!;
            if (Calibrate)
                yield return Seam!;
            yield return EventsNode();
        }
    }

    /// <summary>The painters' movement (only when --defect-bond is set): the second performance and
    /// the guard third, the PTF lenses (painters α_i, closure Σ ln α, the live K₁ chiral mirror) and
    /// the global clock. Built lazily and cached so its trajectories, like the clean one, are each
    /// built exactly once.</summary>
    private PaintersMovement? _painters;
    internal PaintersMovement Painters()
    {
        EnsureEvolved();
        return _painters ??= new PaintersMovement(this, DefectBond!.Value, DeltaJ);
    }

    private TempoCertificationMovement? _tempo;
    /// <summary>The clock movement (only when tempoRatio is set): the two-tempo certification. Built lazily.</summary>
    public TempoCertificationMovement? TempoCertification =>
        TempoRatio is { } r ? (_tempo ??= new TempoCertificationMovement(this, r)) : null;

    private SeamMovement? _seam;
    /// <summary>The seam movement (only when --calibrate is set): the γ₀ extractor / calibration
    /// topology. Built lazily; reads the parent's spectrum only.</summary>
    public SeamMovement? Seam => Calibrate ? (_seam ??= new SeamMovement(this)) : null;

    public InspectablePayload Payload => InspectablePayload.Empty;

    /// <summary>The shared timeline parameters: the t grid and the K = γ·t axis the lenses read.</summary>
    private InspectableNode ScoreNode()
    {
        var tGrid = _tGrid!;
        var k = tGrid.Select(t => Gamma * t).ToArray();
        return new InspectableNode("score",
            summary: $"shared timeline: {TPoints} points, t∈[0,{TMax.ToString("0.###", Inv)}], " +
                     $"K=γ·t∈[0,{(Gamma * TMax).ToString("0.####", Inv)}]; all lenses read the one ρ(t). " +
                     $"(EvolveCount={_evolveCount}: built once.)",
            children: new IInspectable[]
            {
                InspectableNode.RealScalar("t-max", TMax, "0.####"),
                InspectableNode.RealScalar("t-points", TPoints),
                InspectableNode.RealScalar("γ (Takt)", Gamma, "0.####"),
                new InspectableNode("K = γ·t axis",
                    summary: $"dose at end of window K={(Gamma * TMax).ToString("0.####", Inv)}",
                    payload: new InspectablePayload.Curve("K = γ·t", tGrid, k, "t", "K")),
            });
    }

    /// <summary>lens: palindrome — the spectrum's paired structure of THIS system (F1), read off the
    /// same Liouvillian decomposition <see cref="MirrorSystem"/> uses. Honest about whether every
    /// rate finds its 2σ − r partner.</summary>
    private InspectableNode PalindromeLens()
    {
        var chain = new ChainSystem(N, J, Gamma, HType, Topology);
        var channels = Enumerable.Range(0, N).Select(l => new ChannelRate($"q{l}", Gamma)).ToList();
        var mirror = new MirrorSystem(N, chain.BuildHamiltonian(), channels);
        var partners = mirror.PalindromePartners;
        int paired = partners.Count(p => p.PartnerPresent);
        bool holds = mirror.PalindromeHolds;
        return new InspectableNode("lens: palindrome",
            summary: $"F1 pairing verdict: holds = {holds}; {paired}/{partners.Count} rates find their " +
                     $"mirror partner 2σ − r (2σ = {(2.0 * Sigma).ToString("0.####", Inv)}).",
            children: new IInspectable[]
            {
                InspectableNode.RealScalar("slowest rate", mirror.Spectrum.SlowestRate, "0.####"),
                new InspectableNode("clock θ (deg)",
                    summary: (mirror.Rotation.Angle * 180.0 / Math.PI).ToString("0.#", Inv)),
            });
    }

    /// <summary>lens: quarter (CΨ) — a finite global CΨ(t) reading. Reports direction-tagged
    /// ¼ crossings, parabolic-apex predecessor rises above the reporting bar, and the last downward
    /// crossing whose sampled suffix stays below. It does not infer a theorem from this grid.</summary>
    private InspectableNode QuarterLens()
    {
        var cpsi = _cpsi!;
        var tGrid = _tGrid!;
        double start = cpsi[0], min = cpsi.Min();

        var dirs = QuarterCrossingDirections(cpsi);
        int down = dirs.Count(d => d < 0), up = dirs.Count(d => d > 0);
        var (_, samples, floor) = GridFitness(cpsi.Max());
        string gridClause = double.IsInfinity(samples) ? "" : $" [≈{samples.ToString("0.#", Inv)} samples/oscillation]";
        string crossClause = dirs.Length == 0
            ? "no ¼ crossing in window"
            : $"{dirs.Length} ¼ crossing(s): {down}↓ + {up}↑{gridClause}";

        var env = QuarterEnvelope.Of(cpsi, tGrid,
            riseTol: EnvelopeTheoremWitness.RiseReportingBar);
        string envClause = env.RiseCount == 0
            ? $"no predecessor rise above the reporting bar resolved in this finite window " +
              $"(raw max positive Δ={env.MaxRiseMagnitude.ToString("0.#####", Inv)}; not an absence theorem)"
            : $"envelope shows {env.RiseCount} predecessor-rise(s), max Δ={env.MaxRiseMagnitude.ToString("0.#####", Inv)} " +
              $"(peak-clip floor on this grid ≈ {floor.ToString("0.#####", Inv)}) — grid-sensitive, verify with ≥4× t-points; " +
              "a rise that survives refinement is a finite atlas reading, not a theorem verdict";
        string crossingClause = env.LastStayBelowCrossingTime is { } ft
            ? $"last-stay-below crossing at t={ft.ToString("0.###", Inv)} (K={(Gamma * ft).ToString("0.####", Inv)})"
            : "no last-stay-below crossing in this window";

        return new InspectableNode("lens: quarter (CΨ)",
            summary: $"CΨ(0) = {start.ToString("0.####", Inv)}, min = {min.ToString("0.####", Inv)}; {crossClause}. " +
                     $"{envClause}. {crossingClause}.",
            payload: new InspectablePayload.Curve("CΨ(t)", tGrid, cpsi, "t", "CΨ"));
    }

    /// <summary>lens: quarter (local CΨ) — CΨ of the reduced 2-site carrier-pair state along this
    /// configured finite trajectory. Reports its direction-split ¼-crossing count and finite envelope
    /// reading. The reduced open subsystem has no general monotonicity guarantee. A detected
    /// predecessor rise is reported with its bar and grid; refinement is a separate finite reading.
    /// See QuarterEnvelope and PROOF_MONOTONICITY_CPSI.</summary>
    private InspectableNode LocalQuarterLens()
    {
        var local = _localCpsi!;
        var tGrid = _tGrid!;
        double start = local[0], min = local.Min(), max = local.Max();
        string pair = $"({CarrierPair.Site1},{CarrierPair.Site2})";

        var dirs = QuarterCrossingDirections(local);

        // In this branch the carrier pair begins with no shared coherence (local CΨ(0) ≈ 0), and this
        // configured finite trajectory has no quarter crossing. This is a named-window reading.
        if (start <= 1e-12 && dirs.Length == 0)
            return new InspectableNode("lens: quarter (local CΨ)",
                summary: $"2-site reduced ρ on carrier pair {pair}: no pair coherence in this initial " +
                         $"state (local CΨ(0) ≈ 0); the sampled curve reaches at most " +
                         $"{max.ToString("0.####", Inv)} (< ¼), so no quarter crossing in this finite window.",
                payload: new InspectablePayload.Curve("local CΨ(t)", tGrid, local, "t", "local CΨ"));

        int down = dirs.Count(d => d < 0), up = dirs.Count(d => d > 0);
        string crossClause = dirs.Length == 0
            ? "no ¼ crossing in window"
            : $"{dirs.Length} ¼ crossing(s): {down}↓ + {up}↑";

        var env = QuarterEnvelope.Of(local, tGrid,
            riseTol: EnvelopeTheoremWitness.RiseReportingBar);
        var (_, _, floor) = GridFitness(max);
        string envClause = env.RiseCount > 0 && env.FirstRiseTime is { } rt
            ? $"envelope RISES: {env.RiseCount} predecessor-rise(s) above the reporting bar, " +
              $"max positive Δ={env.MaxRiseMagnitude.ToString("0.#####", Inv)} at t={rt.ToString("0.###", Inv)} " +
              $"(no theorem binds the reduced open subsystem; peak-clip floor ≈ {floor.ToString("0.#####", Inv)}). " +
              "This is a named finite-grid reading; compare a separately evolved refinement"
            : $"no predecessor rise above the reporting bar resolved on this grid " +
              $"(raw max positive Δ={env.MaxRiseMagnitude.ToString("0.#####", Inv)})";

        return new InspectableNode("lens: quarter (local CΨ)",
            summary: $"2-site reduced ρ on carrier pair {pair}: local CΨ(0) = {start.ToString("0.####", Inv)}, " +
                     $"min = {min.ToString("0.####", Inv)}, max = {max.ToString("0.####", Inv)}; {crossClause}. " +
                     $"{envClause}.",
            payload: new InspectablePayload.Curve("local CΨ(t)", tGrid, local, "t", "local CΨ"));
    }

    /// <summary>lens: dose (K) — K = γ·t marks, including the finite-window
    /// last-stay-below crossing for both global and local carrier-pair curves.</summary>
    private InspectableNode DoseLens()
    {
        var gEnv = QuarterEnvelope.Of(_cpsi!, _tGrid!,
            riseTol: EnvelopeTheoremWitness.RiseReportingBar);
        string doseClause = gEnv.LastStayBelowCrossingTime is { } gft
            ? $"global final-stay-below dose K = {(Gamma * gft).ToString("0.####", Inv)} (t={gft.ToString("0.###", Inv)})"
            : "no global last-stay-below crossing in this window";

        var lEnv = QuarterEnvelope.Of(_localCpsi!, _tGrid!,
            riseTol: EnvelopeTheoremWitness.RiseReportingBar);
        string localClause = lEnv.LastStayBelowCrossingTime is { } lft
            ? $"; local final-stay-below dose K = {(Gamma * lft).ToString("0.####", Inv)} " +
              $"(carrier pair {CarrierPair.Site1},{CarrierPair.Site2}, t={lft.ToString("0.###", Inv)})"
            : "; no local last-stay-below crossing in this window";

        return new InspectableNode("lens: dose (K)",
            summary: $"K = γ·t reaches {(Gamma * TMax).ToString("0.####", Inv)} at the window end; {doseClause}{localClause}.",
            payload: new InspectablePayload.Curve("K = γ·t", _tGrid!, _dose!, "t", "K"));
    }

    /// <summary>lens: light — the state's light content over time, the purity-weighted mean
    /// popcount(i⊕j) over the coherences; curve payload.</summary>
    private InspectableNode LightLens()
    {
        var light = _light!;
        double start = light[0], end = light[^1];
        return new InspectableNode("lens: light",
            summary: $"light content (purity-weighted mean popcount(i⊕j), the lit-site count): " +
                     $"{start.ToString("0.####", Inv)} → {end.ToString("0.####", Inv)}, " +
                     $"min {light.Min().ToString("0.####", Inv)}, max {light.Max().ToString("0.####", Inv)}.",
            payload: new InspectablePayload.Curve("light(t)", _tGrid!, light, "t", "⟨popcount(i⊕j)⟩"));
    }

    /// <summary>clock — the Taktgeber, promoted to the base symphony (always present). The global clock
    /// off the shared L spectrum: Takt gap (= 2γ floor for a dephasing chain above Q*_gap(N)), τ = 1/gap (the longest
    /// breath, mirroring MirrorSystem.TaktReading), ω_mem, and the inside-visible dial Q = J/γ.</summary>
    private InspectableNode ClockNode()
    {
        var (gap, omega) = Clock;
        double tau = gap > 0.0 ? 1.0 / gap : double.PositiveInfinity;
        string tauStr = double.IsInfinity(tau) ? "∞" : tau.ToString("0.###", Inv);
        return new InspectableNode("clock",
            summary: $"the global clock (the inside-visible time): Takt gap (slowest nonzero decay rate) = " +
                     $"{gap.ToString("0.#####", Inv)} (= 2γ floor for a dephasing chain above Q*_gap(N)), τ = 1/gap = {tauStr} " +
                     $"(the longest breath); ω_mem (max |Im λ| at the gap) = {omega.ToString("0.#####", Inv)}; " +
                     $"Q = J/γ = {(J / Gamma).ToString("0.###", Inv)} (the only dial the inside can read).",
            children: new IInspectable[]
            {
                InspectableNode.RealScalar("Takt gap", gap, "0.######"),
                InspectableNode.RealScalar("τ = 1/gap", double.IsInfinity(tau) ? 0.0 : tau, "0.####"),
                InspectableNode.RealScalar("ω_mem", omega, "0.######"),
                InspectableNode.RealScalar("Q = J/γ", J / Gamma, "0.####"),
            });
    }

    /// <summary>events — the cross-lens axis: every detected event from every lens merged and sorted
    /// by time. THIS NODE IS THE POINT: interplay is coincidence made visible on one axis.</summary>
    private InspectableNode EventsNode()
    {
        var events = BuildEvents();
        var children = events.Select(e => (IInspectable)new InspectableNode(
            displayName: $"t={e.Time.ToString("0.###", Inv)}, K={e.Dose.ToString("0.####", Inv)}",
            summary: $"[{e.Lens}] {e.What}")).ToList();
        return new InspectableNode("events",
            summary: $"{events.Count} cross-lens event(s) on the one timeline, sorted by time; " +
                     "coincidences = adjacency here.",
            children: children);
    }

    // ---- Event detection across the lenses ----

    private sealed record SymphonyEvent(double Time, double Dose, string Lens, string What);

    /// <summary>All detected events merged and sorted by time: every CΨ=¼ crossing (lens quarter),
    /// K reaching {0.25, 0.5, 1.0} (lens dose), and light-content extrema / sign-changes-of-slope
    /// (lens light). The sorted list is the cross-lens axis.</summary>
    private List<SymphonyEvent> BuildEvents()
    {
        EnsureLenses();
        var tGrid = _tGrid!;
        var cpsi = _cpsi!;
        var light = _light!;
        var events = new List<SymphonyEvent>();

        // lens quarter (global): direction-tagged ¼ crossings plus the finite-window
        // last-stay-below crossing. An upward crossing remains a separately tagged observation.
        var globalCrossings = ThresholdCrossings.Extract(cpsi, tGrid, 0.25);
        foreach (var crossing in globalCrossings)
        {
            double tc = crossing.Time;
            string dir = crossing.Direction < 0 ? "down" : "up";
            events.Add(new SymphonyEvent(tc, Gamma * tc, "quarter",
                $"global CΨ crosses ¼ ({dir})"));
        }
        var gEnv = QuarterEnvelope.Of(cpsi, tGrid,
            riseTol: EnvelopeTheoremWitness.RiseReportingBar);
        if (gEnv.LastStayBelowCrossingTime is { } gft)
            events.Add(new SymphonyEvent(gft, Gamma * gft, "quarter",
                "global CΨ last-stay-below crossing (finite window)"));

        // lens local quarter: direction-tagged carrier-pair quarter crossings for this named finite
        // configuration and window.
        var localCrossings = ThresholdCrossings.Extract(_localCpsi!, tGrid, 0.25);
        foreach (var crossing in localCrossings)
        {
            double tc = crossing.Time;
            string dir = crossing.Direction < 0 ? "down" : "up";
            events.Add(new SymphonyEvent(tc, Gamma * tc, "local quarter",
                $"local CΨ (carrier pair {CarrierPair.Site1},{CarrierPair.Site2}) crosses ¼ ({dir})"));
        }

        // lens local quarter: the finite-window last-stay-below crossing and any above-bar predecessor rise.
        var lEnv = QuarterEnvelope.Of(_localCpsi!, tGrid,
            riseTol: EnvelopeTheoremWitness.RiseReportingBar);
        if (lEnv.LastStayBelowCrossingTime is { } lft)
            events.Add(new SymphonyEvent(lft, Gamma * lft, "local quarter",
                $"local CΨ last-stay-below crossing (carrier pair {CarrierPair.Site1},{CarrierPair.Site2}; finite window)"));
        if (lEnv.RiseCount > 0 && lEnv.FirstRiseTime is { } lrt)
            events.Add(new SymphonyEvent(lrt, Gamma * lrt, "local quarter",
                $"local CΨ envelope rises (carrier pair {CarrierPair.Site1},{CarrierPair.Site2}; above reporting bar on this named grid)"));

        // lens dose: K reaching the milestones, within the window.
        foreach (double kMark in new[] { 0.25, 0.5, 1.0 })
        {
            double tMark = kMark / Gamma;
            if (tMark <= TMax + 1e-12)
                events.Add(new SymphonyEvent(tMark, kMark, "dose",
                    $"dose K reaches {kMark.ToString("0.##", Inv)}"));
        }

        // lens light: interior extrema of the light curve (slope sign change).
        for (int s = 1; s < light.Length - 1; s++)
        {
            double dPrev = light[s] - light[s - 1];
            double dNext = light[s + 1] - light[s];
            if (dPrev == 0.0 && dNext == 0.0) continue;
            bool maxHere = dPrev > 0 && dNext <= 0;
            bool minHere = dPrev < 0 && dNext >= 0;
            if (maxHere || minHere)
                events.Add(new SymphonyEvent(tGrid[s], Gamma * tGrid[s], "light",
                    $"light content {(maxHere ? "peaks" : "bottoms")} at {light[s].ToString("0.###", Inv)}"));
        }

        // painters' movement (only when --defect-bond is set): the closure verdict as an event at the
        // window end, and the chiral-mirror deviation only if the K₁ identity is BROKEN.
        if (DefectBond is not null)
        {
            var pm = Painters();
            if (pm.HasLenses)
            {
                events.Add(new SymphonyEvent(TMax, Gamma * TMax, "painters",
                    $"closure {(pm.ClosureInWindow ? "holds" : "out of window")}: " +
                    $"Σ ln α (reliable) = {pm.ClosureSum.ToString("0.####", Inv)}"));
                if (!pm.ChiralMirrorExact)
                    events.Add(new SymphonyEvent(TMax, Gamma * TMax, "painters",
                        $"chiral mirror BROKEN: max site-wise |ΔP| = {pm.ChiralMirrorDeviation.ToString("E2", Inv)}"));
            }
        }

        // the clock movement (only when tempoRatio is set): a single two-tempo certification verdict at
        // the window end. Identical-by-construction-in-K, so no per-step events are duplicated.
        if (TempoRatio is { } rTempo && TempoCertification is { } tempoCert)
            events.Add(new SymphonyEvent(TMax, Gamma * TMax, "clock",
                $"two-tempo certification (γ₀ vs {rTempo.ToString("0.#", Inv)}·γ₀ at fixed Q): " +
                $"{(tempoCert.Pass ? "PASS" : "FAIL")} (max residual {tempoCert.MaxResidual.ToString("E2", Inv)})"));

        events.Sort((a, b) => a.Time.CompareTo(b.Time));
        return events;
    }

    /// <summary>The ¼-crossing times projected from the shared paired extractor. Strict transitions
    /// are interpolated; an interior equality plateau uses its last equality sample. Same-side touches,
    /// constant traces, and boundary plateaux are not crossings.</summary>
    public static List<double> QuarterCrossingTimes(double[] cpsi, double[] tGrid, double threshold = 0.25)
        => ThresholdCrossings.Extract(cpsi, tGrid, threshold).Select(crossing => crossing.Time).ToList();

    /// <summary>The direction of each ¼ crossing of a CΨ array: −1 for a downward crossing (CΨ falls
    /// through ¼), +1 for an upward crossing (it rises back through ¼). Same order as
    /// <see cref="QuarterCrossingTimes(double[], double[], double)"/>.</summary>
    public static int[] QuarterCrossingDirections(double[] cpsi, double threshold = 0.25)
    {
        ArgumentNullException.ThrowIfNull(cpsi);
        double[] indexGrid = Enumerable.Range(0, cpsi.Length).Select(index => (double)index).ToArray();
        return ThresholdCrossings.Extract(cpsi, indexGrid, threshold)
            .Select(crossing => crossing.Direction).ToArray();
    }

    /// <summary>The ¼-crossing times of the GLOBAL CΨ curve (the one trajectory's CΨ(t)).</summary>
    private List<double> QuarterCrossingTimes(double threshold = 0.25)
    {
        EnsureLenses();
        return QuarterCrossingTimes(_cpsi!, _tGrid!, threshold);
    }
}

/// <summary>The painters' movement: the Perspectival Time Field read off ONE Symphony, the piece
/// played a second (defected) and a guard third (δJ/2) time on a single-bond J-defect.
///
/// <para>The physics (ground truth: <c>docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md</c> and
/// <c>simulations/framework/workflows/ptf.py</c>, the reference this ports):</para>
/// <list type="bullet">
///   <item><b>painters</b> — per-site purity P_i(t) of the defected run is a time-rescaling of the
///         clean run, P_B(i, t) ≈ P_A(i, α_i·t); α_i is fitted per site (bounded [0.1, 10], L2 over
///         the grid, P_A cubic-interpolated). f_i = (α_i − 1)/δJ at δJ and at the guard δJ/2; sites
///         where the two disagree, whose clean purity does not move, whose search ends at an end of its range,
///         whose α stays while δJ is halved, or whose α is not of sane magnitude are unreliable and excluded (<see cref="IsReliable"/>).</item>
///   <item><b>closure</b> — Σ_i ln α_i over the reliable sites; ≈ 0 within about ±0.05 for the canonical
///         XY/Z-dephasing protocol at N = 7, γ₀ = 0.05 with |δJ|≤0.1 on the end bond and the starts (|vac⟩ + |ψ_k⟩)/√2, k = 1 to 3 (EQ-014, an
///         empirical regularity, NOT a per-site intrinsic clock); at N = 5 and 6 k = 1 reaches 0.09, and at
///         other bonds the sum can leave the window too. ψ₁ without the vacuum, the BondingMode start here,
///         is outside it at N = 7 on the end bond already at δJ = ±0.02 (+0.13, −0.12).</item>
///   <item><b>chiral mirror</b> — K₁ = Π_{l odd} Z_l; P_i(t; K₁ψ) = P_i(t; ψ) exactly site-wise for
///         the defected XY chain and real ψ (<see cref="Ptf.ChiralMirrorTrajectoryClaim"/>). Reported
///         live as the max site-wise purity deviation between the ψ and K₁ψ defected runs.</item>
///   <item><b>clock</b> — the Takt gap (slowest nonzero decay rate) and ω_mem (max |Im λ| among the
///         modes at the gap) read off the shared L_A eigendecomposition.</item>
/// </list>
///
/// <para><b>Honest declines</b>: the canonical PTF reference is the XY chain; if H is not XY, or the
/// initial state is not real, the movement appears with a "silent: …" summary and no lenses.</para></summary>
public sealed class PaintersMovement : IInspectable
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    /// <summary>Closure-law window: |Σ ln α_i| ≤ this is "in window" (EQ-014, ±0.05).</summary>
    public const double ClosureWindow = 0.05;
    /// <summary>The K₁ chiral mirror is EXACT iff the max site-wise |ΔP| ≤ this; else BROKEN.</summary>
    public const double ChiralExactTol = 1e-10;

    // Guard / reliability thresholds, ported from perspectives_panel.
    private const double AlphaLo = 0.1, AlphaHi = 10.0;
    private const double FMax = 10.0, ConsistencyTol = 0.5, FFloor = 0.5;

    /// <summary>A clean purity that moves by no more than this is taken to stand still. In the Python twin rounding moved
    /// standing purities by up to 6e-14 at N ≤ 5, and by 4e-10 at an exceptional point, where this does not see
    /// them. From ψ₁, at 3 ≤ N ≤ 12 and γ ≤ J, every site moves by 9e-6 or more. A probe of polarization 1e-5, or
    /// γ = 10·J at N = 11, moves sites by less than the floor, and those are refused though they have an α.</summary>
    private const double StillTol = 1e-10;

    /// <summary>An α this close to either end of the search range counts as the end of the search.</summary>
    private const double EndTol = 1e-3;

    /// <summary>The painters' check whether a site's α can be used, from its clean purity and from the fits at δJ and
    /// at the guard δJ/2. Five questions, f = (α − 1)/δJ. Moving: does the clean purity move at all? If it does not,
    /// every α fits alike and the fit stops where rounding leaves it. Inside: did both fits end inside the range that
    /// was searched? At an end the best α may lie beyond it, and the number is the range's and not the site's.
    /// Sane: |f| ≤ 10. Linear: the two f agree within ½·(|f_guard| + ½). Not standing: α − 1 at δJ/2 lies nearer to
    /// half of α − 1 at δJ, where a straight line puts it, than to all of it; an α that stays has f_guard = 2f, and
    /// the linear test passes that. Two f within ¼ of each other are never called standing, so an α that stays
    /// within δJ/4 of 1 is kept.</summary>
    internal static bool IsReliable(double[] cleanPurity, double alpha, double alphaGuard, double deltaJ)
    {
        static bool Inside(double a) => a - AlphaLo >= EndTol && AlphaHi - a >= EndTol;

        double f = (alpha - 1.0) / deltaJ, fGuard = (alphaGuard - 1.0) / (deltaJ / 2.0);
        double atHalf = fGuard / 2.0;   // α − 1 at δJ/2, in units of δJ, where f is α − 1 at δJ
        bool moving = cleanPurity.Max() - cleanPurity.Min() > StillTol;
        bool inside = Inside(alpha) && Inside(alphaGuard);
        bool sane = Math.Abs(f) <= FMax;
        bool linear = Math.Abs(f - fGuard) <= ConsistencyTol * (Math.Abs(fGuard) + FFloor);
        bool standing = Math.Abs(atHalf - f) < Math.Abs(atHalf - f / 2.0)
                     && Math.Abs(f - fGuard) > ConsistencyTol * FFloor;
        return moving && inside && sane && linear && !standing;
    }

    public Symphony Parent { get; }
    public int Bond { get; }
    public double DeltaJ { get; }

    /// <summary>True when the canonical PTF protocol applies (XY chain, real initial state). When
    /// false the movement is silent (no lenses), with <see cref="DeclineReason"/> stating why.</summary>
    public bool HasLenses { get { Ensure(); return _hasLenses; } }
    public string DeclineReason { get { Ensure(); return _declineReason; } }
    private bool _hasLenses;
    private string _declineReason = "";

    // Per-trajectory build accounting: each of the four runs (clean P_A, defected P_B, guard P_guard,
    // K₁ defected) built exactly once. A test guards this.
    private int _buildCount;
    public int BuildCount => _buildCount;

    private int _n;
    private double[]? _tGrid;
    private double[][]? _pA;       // [site][t] clean per-site purity
    private double[][]? _pB;       // [site][t] defected per-site purity
    private double[]? _alpha;      // per-site α_i at δJ
    private double[]? _f;          // per-site f_i = (α−1)/δJ at δJ
    private double[]? _fGuard;     // per-site f_i at the guard δJ/2
    private bool[]? _reliable;     // per-site reliability flag (IsReliable)
    private double _closureSum;    // Σ ln α over reliable sites (NaN if none)
    private double _closureAll;    // Σ ln α over all sites
    private double _chiralDev;     // max site-wise |P_i(t;K₁ψ) − P_i(t;ψ)| on the defected run
    private double _taktGap, _omegaMem;

    public double ClosureSum { get { Ensure(); return _closureSum; } }
    public bool ClosureInWindow => HasLenses && Math.Abs(_closureSum) <= ClosureWindow;
    public double ChiralMirrorDeviation { get { Ensure(); return _chiralDev; } }
    public bool ChiralMirrorExact => HasLenses && _chiralDev <= ChiralExactTol;
    public IReadOnlyList<double> Alphas { get { Ensure(); return _alpha ?? Array.Empty<double>(); } }
    /// <summary>The per-site f-profile f_i = (α_i − 1)/δJ at δJ — the painters' linear response, the
    /// DefectDecoder's dictionary entry for this bond. Empty when the movement is silent.</summary>
    public IReadOnlyList<double> F { get { Ensure(); return _f ?? Array.Empty<double>(); } }
    public IReadOnlyList<bool> Reliable { get { Ensure(); return _reliable ?? Array.Empty<bool>(); } }

    /// <summary>The per-site signed purity-deviation profile g_i = mean_t [P_B(i,t) − P_A(i,t)] over the
    /// painters' grid (a uniform mean; the grid is a uniform linspace [0, 1/γ]). The de-lossed observable:
    /// unlike the α time-rescaling, the signed difference preserves the SIGN and MAGNITUDE of a purity that
    /// departs the "wrong way", so <see cref="DefectDecoder.DecodeDeviation"/> reads the defect sign. It is
    /// a pure reduction of the already-stored trajectories (no α golden-section fit, so no per-site fit can
    /// clamp/degrade). Empty when the movement is silent. (Design + review:
    /// docs/superpowers/specs/2026-06-29-defect-decoder-de-loss-design.md §11.)</summary>
    public IReadOnlyList<double> DeviationProfile
    {
        get
        {
            Ensure();
            if (!_hasLenses || _pA is null || _pB is null || _tGrid is null) return Array.Empty<double>();
            var g = new double[_n];
            for (int i = 0; i < _n; i++)
            {
                double sum = 0.0;
                for (int s = 0; s < _tGrid.Length; s++) sum += _pB[i][s] - _pA[i][s];
                g[i] = sum / _tGrid.Length;
            }
            return g;
        }
    }

    /// <summary>The per-δJ deviation response g_i / δJ — the de-lossed dictionary entry, parallel to
    /// <see cref="F"/> (which is (α_i − 1)/δJ). Empty when the movement is silent.</summary>
    public IReadOnlyList<double> DeviationResponse
    {
        get
        {
            var g = DeviationProfile;   // already Ensure()d; empty when silent
            if (g.Count == 0) return Array.Empty<double>();
            var r = new double[g.Count];
            for (int i = 0; i < g.Count; i++) r[i] = g[i] / DeltaJ;
            return r;
        }
    }

    public PaintersMovement(Symphony parent, int bond, double deltaJ)
    {
        Parent = parent;
        Bond = bond;
        DeltaJ = deltaJ;
    }

    private bool _built;
    private void Ensure()
    {
        if (_built) return;
        _built = true;
        Build();
    }

    private void Build()
    {
        var p = Parent;
        _n = p.N;
        int d = p.Dim;

        // Decline 1: the canonical PTF reference is the XY chain.
        if (p.HType != HamiltonianType.XY)
        {
            _hasLenses = false;
            _declineReason = $"the canonical PTF protocol needs the XY chain (got {p.HType})";
            return;
        }

        // Decline 2: the K₁-conjugation + reality argument needs a real initial state.
        var rho0 = p.BuildInitialState(d);
        if (!IsReal(rho0))
        {
            _hasLenses = false;
            _declineReason = "the canonical PTF protocol needs a real initial state (got a complex ρ(0))";
            return;
        }

        // The defect bond must index into this chain's bonds.
        var chain = new ChainSystem(_n, p.J, p.Gamma, p.HType, p.Topology);
        if (Bond < 0 || Bond >= chain.Bonds.Count)
        {
            _hasLenses = false;
            _declineReason = $"defect bond {Bond} outside [0, {chain.Bonds.Count}) for this topology";
            return;
        }

        _hasLenses = true;

        var H = chain.BuildHamiltonian();
        var gammas = Enumerable.Repeat(p.Gamma, _n).ToArray();
        var L_A = PauliDephasingDissipator.BuildZ(H, gammas);

        var bondPair = chain.Bonds[Bond];
        var V = BondPerturbation.Build(_n, bondPair.Site1, bondPair.Site2, BondPerturbation.Kind.XY);
        var L_B = L_A + (Complex)DeltaJ * V;
        var L_guard = L_A + (Complex)(DeltaJ / 2.0) * V;

        // The shared timeline = the Symphony's grid.
        var tGrid = p.TimeGrid.ToArray();
        _tGrid = tGrid;

        // Per-site Pauli operators X_i, Y_i, Z_i (built once).
        var sitePaulis = new (ComplexMatrix X, ComplexMatrix Y, ComplexMatrix Z)[_n];
        for (int i = 0; i < _n; i++)
            sitePaulis[i] = (PauliString.SiteOp(_n, i, PauliLetter.X),
                             PauliString.SiteOp(_n, i, PauliLetter.Y),
                             PauliString.SiteOp(_n, i, PauliLetter.Z));

        // The clock from L_A (read once, off the SHARED clean eigendecomposition the Symphony kept).
        (_taktGap, _omegaMem) = p.Clock;

        // The four trajectories, each built exactly once (_buildCount contract = 4).
        _pA = PuritySites(_n, L_A, rho0, tGrid, sitePaulis); _buildCount++;            // clean
        _pB = PuritySites(_n, L_B, rho0, tGrid, sitePaulis); _buildCount++;            // defected (second performance)
        var pGuardSites = PuritySites(_n, L_guard, rho0, tGrid, sitePaulis); _buildCount++;   // guard (δJ/2)

        // The K₁ chiral-mirror run: same defected system, initial state K₁ψ.
        var rhoK1 = ConjugateByK1(rho0);
        var pBk1 = PuritySites(_n, L_B, rhoK1, tGrid, sitePaulis); _buildCount++;
        double dev = 0.0;
        for (int i = 0; i < _n; i++)
            for (int s = 0; s < tGrid.Length; s++)
                dev = Math.Max(dev, Math.Abs(_pB[i][s] - pBk1[i][s]));
        _chiralDev = dev;

        // Per-site α fits at δJ and the guard δJ/2, then the reliability guard + closure.
        _alpha = new double[_n];
        var alphaGuard = new double[_n];
        for (int i = 0; i < _n; i++)
        {
            _alpha[i] = FitAlpha(tGrid, _pA[i], _pB[i]);
            alphaGuard[i] = FitAlpha(tGrid, _pA[i], pGuardSites[i]);
        }

        _f = new double[_n];
        _fGuard = new double[_n];
        _reliable = new bool[_n];
        for (int i = 0; i < _n; i++)
        {
            _f[i] = (_alpha[i] - 1.0) / DeltaJ;
            _fGuard[i] = (alphaGuard[i] - 1.0) / (DeltaJ / 2.0);
            _reliable[i] = IsReliable(_pA[i], _alpha[i], alphaGuard[i], DeltaJ);
        }

        double sumReliable = 0.0; int nReliable = 0;
        double sumAll = 0.0;
        for (int i = 0; i < _n; i++)
        {
            double la = Math.Log(Math.Max(_alpha[i], 1e-30));
            sumAll += la;
            if (_reliable[i]) { sumReliable += la; nReliable++; }
        }
        _closureAll = sumAll;
        _closureSum = nReliable > 0 ? sumReliable : double.NaN;
    }

    /// <summary>Per-site purity P_i(t) = ½(1 + ⟨X_i⟩² + ⟨Y_i⟩² + ⟨Z_i⟩²) along the spectral evolution
    /// of L from ρ0 on tGrid. One eigendecomposition of L, one mat-vec per step (the same propagation
    /// the Symphony uses). Counts one trajectory build.</summary>
    internal static double[][] PuritySites(int n, ComplexMatrix L, ComplexMatrix rho0, double[] tGrid,
        (ComplexMatrix X, ComplexMatrix Y, ComplexMatrix Z)[] sitePaulis)
    {
        int d = rho0.RowCount;
        int dim2 = d * d;

        var vec0 = ComplexVector.Build.Dense(dim2);
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++)
                vec0[a * d + b] = rho0[a, b];
        var evolution = new LiouvillianEvolution(L, vec0);

        var purity = new double[n][];
        for (int i = 0; i < n; i++) purity[i] = new double[tGrid.Length];

        var rhoT = ComplexMatrix.Build.Dense(d, d);
        for (int s = 0; s < tGrid.Length; s++)
        {
            var vecT = evolution.At(tGrid[s]);
            for (int a = 0; a < d; a++)
                for (int b = 0; b < d; b++)
                    rhoT[a, b] = vecT[a * d + b];
            // Hermitize for numerical safety (matches the Python reference).
            for (int a = 0; a < d; a++)
                for (int b = a + 1; b < d; b++)
                {
                    var avg = 0.5 * (rhoT[a, b] + Complex.Conjugate(rhoT[b, a]));
                    rhoT[a, b] = avg;
                    rhoT[b, a] = Complex.Conjugate(avg);
                }
            for (int i = 0; i < n; i++)
            {
                double x = Trace(sitePaulis[i].X, rhoT);
                double y = Trace(sitePaulis[i].Y, rhoT);
                double z = Trace(sitePaulis[i].Z, rhoT);
                purity[i][s] = 0.5 * (1.0 + x * x + y * y + z * z);
            }
        }

        return purity;
    }

    /// <summary>Re(Tr(Op·ρ)) — the expectation of a Hermitian operator in state ρ.</summary>
    private static double Trace(ComplexMatrix op, ComplexMatrix rho)
    {
        int d = op.RowCount;
        Complex tr = Complex.Zero;
        for (int a = 0; a < d; a++)
            for (int c = 0; c < d; c++)
                tr += op[a, c] * rho[c, a];
        return tr.Real;
    }

    /// <summary>Fit α ∈ [0.1, 10] minimizing Σ_t (P_A(α·t) − P_B(t))² (golden-section search; P_A is
    /// interpolated by a natural cubic spline (the Python twin's interp1d takes not-a-knot ends), clamped to the
    /// endpoint values off-grid, the scipy fill_value=(y0, y_end) the reference uses).</summary>
    internal static double FitAlpha(double[] tGrid, double[] pA, double[] pB)
    {
        var spline = new NaturalCubicSpline(tGrid, pA);

        double Mse(double alpha)
        {
            double sum = 0.0;
            for (int s = 0; s < tGrid.Length; s++)
            {
                double dv = spline.Eval(alpha * tGrid[s]) - pB[s];
                sum += dv * dv;
            }
            return sum / tGrid.Length;
        }

        // Global grid-seed over [AlphaLo, AlphaHi] to locate the global basin FIRST: a bare
        // golden-section (like scipy's bounded-Brent) traps in a local basin on featureless /
        // multimodal landscapes (a site far from the defect, P_A ≈ P_B) — e.g. Bell+ at γ=0.05
        // returned α ≈ 4–6 where the true global is ≈ 1.016 (MSE ~100–300× worse, brute-grid
        // confirmed; arc ptf_bonding_class_guard). The seed finds the basin; the golden-section
        // refines within it. Mirrors simulations/framework/workflows/ptf.py _alpha_fit_one_site.
        const int seeds = 512;
        double aBest = AlphaLo, fBest = Mse(AlphaLo);
        for (int g = 1; g < seeds; g++)
        {
            double ag = AlphaLo + (AlphaHi - AlphaLo) * g / (seeds - 1.0);
            double fg = Mse(ag);
            if (fg < fBest) { fBest = fg; aBest = ag; }
        }
        double step = (AlphaHi - AlphaLo) / (seeds - 1.0);

        // Golden-section refine inside the winning bracket [aBest−step, aBest+step].
        const double gr = 0.6180339887498949;
        double a = Math.Max(AlphaLo, aBest - step), b = Math.Min(AlphaHi, aBest + step);
        double c = b - gr * (b - a), dd = a + gr * (b - a);
        double fc = Mse(c), fd = Mse(dd);
        // refine to the SAME 1e-7 width the pre-grid-seed golden-section used: tighter (1e-9) resolves the
        // sub-1e-9 floating-point difference between the J and r·J trajectories and breaks the tempo-purity
        // certification (PaintersResidual 3.7e-9 > 1e-9 PassTol); 1e-7 keeps the trap fix and the tempo-purity.
        for (int it = 0; it < 200 && (b - a) > 1e-7; it++)
        {
            if (fc < fd) { b = dd; dd = c; fd = fc; c = b - gr * (b - a); fc = Mse(c); }
            else { a = c; c = dd; fc = fd; dd = a + gr * (b - a); fd = Mse(dd); }
        }
        double refined = 0.5 * (a + b);
        return Mse(refined) <= fBest ? refined : aBest;   // never worse than the best grid point
    }

    /// <summary>A natural cubic spline through (x, y), second derivative zero at both ends. The Python twin's
    /// interp1d(kind='cubic') is not-a-knot at the ends, so the two curves differ there. Off the grid it holds
    /// the endpoint values (scipy fill_value=(y[0], y[-1])). x must be strictly ascending.</summary>
    private sealed class NaturalCubicSpline
    {
        private readonly double[] _x, _y, _m;   // _m = second derivatives at the knots

        public NaturalCubicSpline(double[] x, double[] y)
        {
            _x = x; _y = y;
            int n = x.Length;
            _m = new double[n];
            if (n < 3) return;   // n<3: Eval falls back to linear

            // Solve the tridiagonal system for the second derivatives (natural BCs m[0]=m[n-1]=0).
            var sub = new double[n];   // sub-diagonal
            var diag = new double[n];
            var sup = new double[n];   // super-diagonal
            var rhs = new double[n];
            diag[0] = 1.0; rhs[0] = 0.0;
            diag[n - 1] = 1.0; rhs[n - 1] = 0.0;
            for (int i = 1; i < n - 1; i++)
            {
                double hi = x[i] - x[i - 1];
                double hip = x[i + 1] - x[i];
                sub[i] = hi;
                diag[i] = 2.0 * (hi + hip);
                sup[i] = hip;
                rhs[i] = 6.0 * ((y[i + 1] - y[i]) / hip - (y[i] - y[i - 1]) / hi);
            }
            // Thomas algorithm.
            for (int i = 1; i < n; i++)
            {
                double w = sub[i] / diag[i - 1];
                diag[i] -= w * sup[i - 1];
                rhs[i] -= w * rhs[i - 1];
            }
            _m[n - 1] = rhs[n - 1] / diag[n - 1];
            for (int i = n - 2; i >= 0; i--)
                _m[i] = (rhs[i] - sup[i] * _m[i + 1]) / diag[i];
        }

        public double Eval(double xq)
        {
            var x = _x; var y = _y;
            int n = x.Length;
            if (xq <= x[0]) return y[0];
            if (xq >= x[n - 1]) return y[n - 1];
            int lo = 0, hi = n - 1;
            while (hi - lo > 1)
            {
                int mid = (lo + hi) >> 1;
                if (x[mid] <= xq) lo = mid; else hi = mid;
            }
            int j = lo;
            double h = x[j + 1] - x[j];
            if (n < 3)   // linear fallback
                return y[j] + (y[j + 1] - y[j]) * (xq - x[j]) / h;
            double a = (x[j + 1] - xq) / h;
            double b = (xq - x[j]) / h;
            return a * y[j] + b * y[j + 1]
                 + ((a * a * a - a) * _m[j] + (b * b * b - b) * _m[j + 1]) * (h * h) / 6.0;
        }
    }

    /// <summary>K₁ = Π_{l odd} Z_l conjugation of ρ0 (the odd-sublattice Z product, 0-indexed). K₁ is
    /// diagonal ±1, so K₁ρK₁ flips the sign of ρ[a,b] when a and b differ in odd-site parity.</summary>
    private ComplexMatrix ConjugateByK1(ComplexMatrix rho0)
    {
        int d = rho0.RowCount;
        var sign = new int[d];
        for (int a = 0; a < d; a++)
        {
            int s = 1;
            // bit l (0-indexed site) is the (N-1-l)-th bit (site 0 = most-significant), matching
            // Symphony.BuildInitialState. K₁ applies Z on odd sites l = 1, 3, 5, …
            for (int l = 1; l < _n; l += 2)
            {
                int bit = (a >> (_n - 1 - l)) & 1;
                if (bit == 1) s = -s;
            }
            sign[a] = s;
        }
        var outM = ComplexMatrix.Build.Dense(d, d);
        for (int a = 0; a < d; a++)
            for (int b = 0; b < d; b++)
                outM[a, b] = sign[a] * sign[b] * rho0[a, b];
        return outM;
    }

    private static bool IsReal(ComplexMatrix m, double tol = 1e-12)
    {
        for (int a = 0; a < m.RowCount; a++)
            for (int b = 0; b < m.ColumnCount; b++)
                if (Math.Abs(m[a, b].Imaginary) > tol) return false;
        return true;
    }

    // ---- IInspectable ----

    public string DisplayName => "movement: painters";

    public string Summary
    {
        get
        {
            Ensure();
            if (!HasLenses)
                return $"silent: {DeclineReason}.";
            int nReliable = _reliable!.Count(r => r);
            string mirror = ChiralMirrorExact
                ? $"chiral mirror EXACT (max |ΔP| = {_chiralDev.ToString("E2", Inv)})"
                : $"chiral mirror BROKEN (max |ΔP| = {_chiralDev.ToString("E2", Inv)})";
            return $"the piece played twice (clean + defected on bond {Bond}, δJ={DeltaJ.ToString("0.###", Inv)}) " +
                   $"plus the guard third (δJ/2); painters α over {_n} sites ({nReliable} reliable); " +
                   $"closure Σ ln α = {_closureSum.ToString("0.####", Inv)} " +
                   $"({(ClosureInWindow ? "in" : "out of")} the ±{ClosureWindow.ToString("0.##", Inv)} window); {mirror}.";
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;

    public IEnumerable<IInspectable> Children
    {
        get
        {
            Ensure();
            if (!HasLenses) yield break;
            yield return SecondPerformanceNode();
            yield return PaintersLens();
            yield return ClosureLens();
            yield return ChiralMirrorLens();
            yield return ReadBackNode();
            yield return ClockNode();
        }
    }

    /// <summary>the decoder reads back — the closed-loop self-test. The movement calibrates a
    /// DefectDecoder for its own (N, J, γ) — at the FIXED canonical δJ_cal, independent of this
    /// movement's own δJ — and decodes its OWN α-profile: the decoder should return the movement's
    /// actual (Bond, δJ). The summary states the decoded bond and strength, whether they match the
    /// truth, and the least-squares residual as the confidence.
    ///
    /// <para>Calibrating at the movement's own δJ would be circular: the dictionary entry for this
    /// movement's bond would be the very profile being decoded, a self-test that cannot fail (residual
    /// exactly 0.0, strength error exactly 0%). The decoder is calibrated at the fixed canonical
    /// δJ_cal (= <see cref="DefectDecoder.DefaultDeltaJCal"/>) instead, so an off-calibration movement
    /// (δJ ≠ δJ_cal) yields honest nonzero confidence numbers; only the canonical movement (δJ = δJ_cal)
    /// lands exactly on the calibration point and reads back exact.</para>
    ///
    /// <para>Cost note: calibration builds N−1 extra painters performances (one per bond). Those are
    /// counted on the decoder's own <see cref="DefectDecoder.CalibrationBuildCount"/>, NOT on this
    /// movement's <see cref="BuildCount"/> (which stays exactly 4: P_A, P_B, P_guard, K₁). The two
    /// accountings are kept separate on purpose so the movement-level BuildCount contract is unchanged.</para></summary>
    private InspectableNode ReadBackNode()
    {
        // N is guarded to 3..5 by the decoder; the painters movement allows N=2, where there is no
        // interior bond to decode. Decline honestly in that case rather than throwing.
        if (_n < 3 || _n > 5)
            return new InspectableNode("the decoder reads back",
                summary: $"the decoder needs N in 3..5 (an interior bond to locate); this movement is at N={_n}, " +
                         "so the read-back self-test does not run here.");

        // Calibrate at the FIXED canonical δJ_cal, NOT this movement's δJ (the latter would be circular).
        var decoder = DefectDecoder.Calibrate(_n, Parent.J, Parent.Gamma, DefectDecoder.DefaultDeltaJCal);
        var result = decoder.Decode(_alpha!);
        bool bondMatch = result.Bond == Bond;
        bool truthAmongCandidates = result.Bond == Bond || result.RunnerUpBond == Bond;
        double strengthErr = Math.Abs(DeltaJ) > 0 ? Math.Abs(result.DeltaJ - DeltaJ) / Math.Abs(DeltaJ) : 0.0;
        string verdict = bondMatch ? "match" : "MISMATCH";

        if (result.IsAmbiguous)
        {
            double ratio = result.Residual > 0 ? result.RunnerUpResidual / result.Residual : double.PositiveInfinity;
            return new InspectableNode("the decoder reads back",
                summary: $"the movement hands the decoder its OWN per-site reading (calibrated at the fixed " +
                         $"δJ_cal = {DefectDecoder.DefaultDeltaJCal.ToString(Inv)}, not this movement's δJ). " +
                         $"Ambiguous reading: bond {result.Bond} at {result.DeltaJ.ToString("0.#####", Inv)} or " +
                         $"bond {result.RunnerUpBond} at {result.RunnerUpDeltaJ.ToString("0.#####", Inv)} " +
                         $"(residuals within {ratio.ToString("0.##", Inv)}×); a single α-profile cannot separate " +
                         $"these two letters. Truth: bond {Bond} at {DeltaJ.ToString("0.#####", Inv)} ⟹ " +
                         $"{(truthAmongCandidates ? "truth is among the two candidates" : "TRUTH NOT AMONG CANDIDATES")}. " +
                         $"Calibration cost: {decoder.CalibrationBuildCount} extra performances (counted on the decoder, " +
                         $"not this movement's BuildCount={_buildCount}).");
        }

        return new InspectableNode("the decoder reads back",
            summary: $"the movement hands the decoder its OWN per-site reading (calibrated at the fixed " +
                     $"δJ_cal = {DefectDecoder.DefaultDeltaJCal.ToString(Inv)}, not this movement's δJ); " +
                     $"the decoder returns bond {result.Bond} at strength {result.DeltaJ.ToString("0.#####", Inv)} " +
                     $"(truth: bond {Bond} at {DeltaJ.ToString("0.#####", Inv)}) ⟹ {verdict}; " +
                     $"strength error {(strengthErr * 100).ToString("0.#", Inv)} %, residual " +
                     $"{result.Residual.ToString("E2", Inv)} (the confidence — smaller is surer). " +
                     $"Calibration cost: {decoder.CalibrationBuildCount} extra performances (counted on the decoder, " +
                     $"not this movement's BuildCount={_buildCount}).");
    }

    private InspectableNode SecondPerformanceNode() =>
        new InspectableNode("the second performance",
            summary: $"the piece is played twice — clean (L_A) and defected (L_B = L_A + δJ·V on bond {Bond}) " +
                     $"— plus a guard third at δJ/2 for the reliability guard. Each trajectory built exactly " +
                     $"once (BuildCount={_buildCount}: P_A, P_B, P_guard, and the K₁ run).");

    private InspectableNode PaintersLens()
    {
        var children = new List<IInspectable>();
        for (int i = 0; i < _n; i++)
            children.Add(new InspectableNode($"site {i}",
                summary: $"α = {_alpha![i].ToString("0.#####", Inv)}, f = (α−1)/δJ = {_f![i].ToString("0.###", Inv)} " +
                         $"(guard f = {_fGuard![i].ToString("0.###", Inv)}); {(_reliable![i] ? "reliable" : "UNRELIABLE")}",
                payload: new InspectablePayload.Real($"α (site {i})", _alpha[i], "0.#####")));
        int nReliable = _reliable!.Count(r => r);
        return new InspectableNode("lens: painters",
            summary: $"per-site time-rescaling α_i: P_B(i, t) ≈ P_A(i, α_i·t); {nReliable}/{_n} sites reliable " +
                     $"(clean purity moving, α inside the searched range, |f|≤{FMax.ToString("0", Inv)}, and α following δJ when it is halved).",
            children: children);
    }

    private InspectableNode ClosureLens() =>
        new InspectableNode("lens: closure",
            summary: $"Σ_i ln α_i over the reliable sites = {_closureSum.ToString("0.######", Inv)}; " +
                     $"{(ClosureInWindow ? "IN" : "OUT OF")} the ±{ClosureWindow.ToString("0.##", Inv)} window " +
                     $"(Σ over all sites = {_closureAll.ToString("0.####", Inv)}). " +
                     "HONEST SCOPE: α_i is per-(site, purity, state, event); the closure is the EQ-014 " +
                     "empirical regularity for (|vac⟩ + |ψ_k⟩)/√2, k = 1 to 3, on the XY chain at N = 7, γ₀ = 0.05 " +
                     "with |δJ|≤0.1 on the end bond, NOT an intrinsic per-site clock.");

    private InspectableNode ChiralMirrorLens() =>
        new InspectableNode("lens: chiral mirror",
            summary: $"K₁ = Π_{{l odd}} Z_l: max site-wise |P_i(t; K₁ψ) − P_i(t; ψ)| on the defected run = " +
                     $"{_chiralDev.ToString("E3", Inv)} ⟹ {(ChiralMirrorExact ? "EXACT (≤1e-10)" : "BROKEN")}. " +
                     "The PTF surviving Tier-1 law (EQ-014); see ChiralMirrorTrajectoryClaim " +
                     "(docs/proofs/PROOF_PTF_CHIRAL_MIRROR_RATE_LAW.md).");

    private InspectableNode ClockNode() =>
        new InspectableNode("clock",
            summary: $"global clock from the shared L_A spectrum: Takt gap (slowest nonzero decay rate) = " +
                     $"{_taktGap.ToString("0.#####", Inv)} (= 2γ floor for a dephasing chain above Q*_gap(N)), " +
                     $"ω_mem (max |Im λ| at the gap) = {_omegaMem.ToString("0.#####", Inv)}.",
            children: new IInspectable[]
            {
                InspectableNode.RealScalar("Takt gap", _taktGap, "0.######"),
                InspectableNode.RealScalar("ω_mem", _omegaMem, "0.######"),
            });
}

/// <summary>The clock movement: the two-tempo certification. γ₀ is the Universal Carrier — invisible from
/// inside, where only Q = J/γ₀ and K = γ₀·t are real. This plays the SAME piece at a second tempo r·γ₀
/// (every dimensionful coupling scaled by r: J, γ, and the painters' δJ; the window ÷r; the same tPoints,
/// so the K-grid K_i = γ·t_i is identical) and checks that every dimensionless lens curve agrees within
/// the configured numerical tolerance at matched K, as predicted by the exact generator scaling identity.
///
/// <para>This CERTIFIES the instruments; it does NOT confirm a law of nature. The invariance is exact
/// algebra: scaling J and γ by r scales the whole Lindbladian L → r·L, so ρ(t; r·L) = ρ(r·t; L)
/// identically (verified ≈5.5e-16). The residual is an implementation invariant; a lens that breaks it
/// has smuggled absolute time — it "sees the carrier". The verdict says "exact identity, certified",
/// never "theorem confirmed".</para></summary>
public sealed class TempoCertificationMovement : IInspectable
{
    private static readonly System.Globalization.CultureInfo Inv = System.Globalization.CultureInfo.InvariantCulture;

    /// <summary>A certified lens's matched-K residual must be ≤ this. The exact identity gives ≈1e-16; any
    /// time-smuggling lens breaks it by O(1). Conditioning-bound (certification is for moderate r ~ 10-100).</summary>
    public const double PassTol = 1e-9;

    public Symphony Parent { get; }
    public double R { get; }

    public TempoCertificationMovement(Symphony parent, double r) { Parent = parent; R = r; }

    private bool _built;
    private Symphony? _second;
    private double _residGlobal, _residLocal, _residLight, _residK, _maxResidual;
    private double _paintersResidual;

    private void Ensure()
    {
        if (_built) return;
        _built = true;
        var p = Parent;
        // The second performance: every dimensionful coupling ×r (J, γ, AND the painters' δJ; δJ/J fixed),
        // the window ÷r, the SAME tPoints ⟹ the same K-grid. NOT a recursive tempoRatio.
        _second = new Symphony(p.N, R * p.J, R * p.Gamma, p.HType, p.Topology, p.InitialState,
            p.TMax / R, p.TPoints, p.DefectBond, R * p.DeltaJ, p.CarrierPair);

        var gA = p.States.Select(Symphony.Cpsi).ToArray();
        var gB = _second.States.Select(Symphony.Cpsi).ToArray();
        var lA = p.States.Select(p.LocalCpsi).ToArray();
        var lB = _second.States.Select(_second.LocalCpsi).ToArray();
        var liA = p.States.Select(Symphony.LightContent).ToArray();
        var liB = _second.States.Select(Symphony.LightContent).ToArray();
        var kA = p.TimeGrid.Select(t => p.Gamma * t).ToArray();
        var kB = _second.TimeGrid.Select(t => _second.Gamma * t).ToArray();

        _residGlobal = MaxAbsDiff(gA, gB);
        _residLocal = MaxAbsDiff(lA, lB);
        _residLight = MaxAbsDiff(liA, liB);
        _residK = MaxAbsDiff(kA, kB);
        _maxResidual = Math.Max(Math.Max(_residGlobal, _residLocal), Math.Max(_residLight, _residK));

        // The painters arm: when the defect is in play, α and the closure Σ ln α must be (Q,K)-pure too
        // (the second performance scaled δJ by r above). If the painters declined (no lenses), the arm is 0.
        _paintersResidual = 0.0;
        if (p.DefectBond is not null)
        {
            var pmA = p.Painters();
            var pmB = _second!.Painters();
            if (pmA.HasLenses && pmB.HasLenses)
            {
                double aRes = MaxAbsDiff(pmA.Alphas.ToArray(), pmB.Alphas.ToArray());
                double cRes = Math.Abs(pmA.ClosureSum - pmB.ClosureSum);
                _paintersResidual = Math.Max(aRes, cRes);
                _maxResidual = Math.Max(_maxResidual, _paintersResidual);
            }
        }
    }

    /// <summary>The max absolute element-wise difference of two equal-length curves; the certification
    /// residual. Static and pure so the guard logic is directly testable.</summary>
    public static double MaxAbsDiff(double[] a, double[] b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);
        if (a.Length != b.Length)
            throw new ArgumentException("curves must have equal length.");
        double m = 0.0;
        for (int i = 0; i < a.Length; i++)
        {
            if (!double.IsFinite(a[i]) || !double.IsFinite(b[i]))
                throw new ArgumentException("curve values must be finite.");
            m = Math.Max(m, Math.Abs(a[i] - b[i]));
        }
        return m;
    }

    public Symphony Second { get { Ensure(); return _second!; } }
    public double MaxResidual { get { Ensure(); return _maxResidual; } }
    /// <summary>The painters arm residual: max |α_i − α'_i| and |Σ ln α − Σ ln α'| between tempos (0 when
    /// the painters are not in play or declined). With δJ scaled by r this is machine epsilon.</summary>
    public double PaintersResidual { get { Ensure(); return _paintersResidual; } }
    public bool Pass => MaxResidual <= PassTol;
    /// <summary>How many times the second performance evolved its trajectory (must be 1).</summary>
    public int SecondEvolveCount { get { Ensure(); return _second!.EvolveCount; } }

    public string DisplayName => "movement: the clock";

    public string Summary
    {
        get
        {
            Ensure();
            return Pass
                ? $"two tempos (γ₀, {R.ToString("0.#", Inv)}·γ₀ at fixed Q = {(Parent.J / Parent.Gamma).ToString("0.###", Inv)}): " +
                  $"the inside cannot tell them apart: max residual {_maxResidual.ToString("E2", Inv)} across the " +
                  "dimensionless lenses (exact rescaling identity, certified, NOT a theorem confirmed)."
                : $"two-tempo certification FAILED: max residual {_maxResidual.ToString("E2", Inv)} > {PassTol.ToString("E0", Inv)}: " +
                  "a lens sees the carrier (absolute time leaked).";
        }
    }

    public IEnumerable<IInspectable> Children
    {
        get
        {
            Ensure();
            yield return LensNode("global CΨ", _residGlobal);
            yield return LensNode("local CΨ (carrier pair)", _residLocal);
            yield return LensNode("light content", _residLight);
            yield return new InspectableNode("the K-grid",
                summary: $"K_i = γ·t_i identical at both tempos (same tPoints, window ÷r): residual {_residK.ToString("E2", Inv)}.");
            var (gapA, omA) = Parent.Clock;
            var (gapB, omB) = _second!.Clock;
            yield return new InspectableNode("the clock comparison (the hands spin r× faster)",
                summary: $"gap {gapA.ToString("0.#####", Inv)} → {gapB.ToString("0.#####", Inv)} " +
                         $"(ratio {(gapA > 0 ? (gapB / gapA) : 0.0).ToString("0.##", Inv)}), " +
                         $"ω_mem {omA.ToString("0.#####", Inv)} → {omB.ToString("0.#####", Inv)}: the clock is " +
                         "dimensionful and scales by r: the hands spin r× faster, but the song (every (Q,K)-lens) is the same.");
            if (Parent.DefectBond is not null)
                yield return new InspectableNode("the painters arm (α, closure)",
                    summary: $"with the defect rescaled by r, the per-site α and the closure Σ ln α are (Q,K)-pure: " +
                             $"residual {_paintersResidual.ToString("E2", Inv)} " +
                             $"({(_paintersResidual <= PassTol ? "PASS" : "FAIL: the α fit smuggled absolute time")}).");
        }
    }

    private InspectableNode LensNode(string lens, double residual)
    {
        bool pass = residual <= PassTol;
        return new InspectableNode($"lens: {lens}",
            summary: pass
                ? $"matched-K residual {residual.ToString("E2", Inv)} ≤ {PassTol.ToString("E0", Inv)}: PASS, a pure (Q,K)-observable."
                : $"matched-K residual {residual.ToString("E2", Inv)} > {PassTol.ToString("E0", Inv)}: FAIL: this lens sees the carrier: absolute time leaked.");
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}

/// <summary>The seam movement (movement 4): the converse of the clock movement, the calibration
/// topology of reflections/ON_HOW_THE_CARRIER_SHOWS_ITSELF.md. Where the clock movement certifies that
/// dimensionless lenses CANNOT see the carrier γ₀, the seam movement takes the seams that DO see it —
/// the dimensionful rate (takt gap = 2γ₀) and frequency (coherence hand ω_mem = J·ρ, the topology band
/// edge — chain 2cos(π/(N+1)), star √(N−1), ring 2; Unit TopologyBandEdge) — and recovers (γ₀, J),
/// gating their over-determination through the inside-known Q = J/γ₀.
///
/// <para>Spectrum-only: it reads the parent's <see cref="Symphony.Clock"/> (the already-computed
/// Liouvillian eigenvalues), never the ρ(t) trajectory, so the parent's EvolveCount stays 1.</para>
///
/// <para>Both anchors are TWO-SIDED: exact above the coherence horizon Q*(N), and both break below it
/// (the same overdamped transition takes the J-anchor's band edge AND drops the slowest real part below
/// the γ-anchor's 2γ₀ floor). The shared regime flag <see cref="Protected"/> is the live
/// BandEdgeIsTheGapMode test (|gap − 2γ₀| &lt; tol AND |ω_mem − band edge| &lt; tol). The J-anchor and
/// the gate are XY-normalization-specific (the band edge formula); the γ-anchor is normalization-free.
///
/// <para>With the synthetic peg (the model's own γ₀), the in-regime pass J_rec/γ₀_rec = Q is exact
/// algebra; the gate's live content is a DOMAIN DETECTOR — it fires when the spectrum leaves the
/// (XY, Q ≥ Q*(N)) region. Typed homes: <c>UniversalCarrierClaim</c> (γ₀ as carrier),
/// <c>CoherenceHorizonClaim</c> (the Q*(N) boundary), <c>AbsorptionTheoremClaim</c> (the 2γ₀ floor),
/// <c>ClockHandLadderClaim</c> / F2b (the band edge).</para></summary>
public sealed class SeamMovement : IInspectable
{
    private static readonly System.Globalization.CultureInfo Inv = System.Globalization.CultureInfo.InvariantCulture;

    /// <summary>Regime / gate tolerance (matches ClockHandLadderWitness.BandEdgeIsTheGapMode = 1e-6).</summary>
    public const double Tol = 1e-6;

    /// <summary>The closed-form N=2 Bell+/Z final-stay-below crossing dose from F25, not a sampled
    /// ρ(t) value. This consumer points directly at the canonical typed constant.</summary>
    public const double KFinalStayBelowCrossingDoseN2 = CpsiBellPlus.CuspK.PureZ;

    public Symphony Parent { get; }
    public SeamMovement(Symphony parent) { Parent = parent; }

    private bool _built;
    private double _gap, _omega, _q, _gammaRec, _bandEdge, _rho, _jRec, _ratio, _gateResidual;
    private bool _xyOk, _protected, _gatePass;

    private void Ensure()
    {
        if (_built) return;
        _built = true;
        var p = Parent;
        var (gap, omega) = p.Clock;   // spectrum-only; reuses the parent's one evolution
        _gap = gap;
        _omega = omega;
        _q = p.J / p.Gamma;
        _xyOk = p.HType == HamiltonianType.XY;

        // γ-anchor: the dephasing floor gap = 2γ₀ ⟹ γ₀_rec = gap/2 (normalization-free).
        // PRECONDITION: gap = 2γ₀ holds only above the D6 coupling threshold Q*_gap(N) in Q = J/γ
        // (0.50, 0.80, 1.34, 1.82 at N = 2..5 on the Heisenberg chain, Pauli-J units).
        // Below it the gap is Zeno-suppressed and this inversion returns a γ₀ that is too
        // small. See PROOF_ABSORPTION_THEOREM.md §4.3.
        _gammaRec = gap / 2.0;

        // The shared regime flag (BandEdgeIsTheGapMode, inlined on the parent spectrum). N=2 uses the
        // pulled hand 2√(J²−γ²); N≥3 the topology band edge J·ρ (Unit 1: chain ρ=2cos(π/(N+1)),
        // star √(N−1), ring 2). _rho is the adjacency spectral radius of the parent's topology.
        if (p.N == 2)
        {
            _rho = p.Gamma < p.J ? 2.0 * Math.Sqrt(p.J * p.J - p.Gamma * p.Gamma) / p.J : 0.0;  // pulled hand / J (N=2 only)
            _bandEdge = _rho * p.J;
        }
        else
        {
            var bonds = new ChainSystem(p.N, p.J, p.Gamma, p.HType, p.Topology).Bonds;
            _rho = TopologyBandEdge.SpectralRadius(p.N, bonds);
            _bandEdge = _rho * p.J;
        }
        _protected = Math.Abs(_gap - 2.0 * p.Gamma) < Tol
                     && _bandEdge > 0.0
                     && Math.Abs(_omega - _bandEdge) < Tol;

        // J-anchor: invert the band edge for J (XY only, in-regime only). N=2 uses the pulled hand
        // J = √((ω/2)² + γ²); N≥3 the topology band edge J·ρ ⟹ J_rec = ω / ρ.
        if (_xyOk && _protected)
            _jRec = p.N == 2
                ? Math.Sqrt((_omega / 2.0) * (_omega / 2.0) + p.Gamma * p.Gamma)
                : _omega / _rho;
        else
            _jRec = 0.0;
        // The gate: over-determination J_rec/γ₀_rec == Q. With the synthetic peg the in-regime pass is
        // exact algebra; the gate's live content is detecting departure from the (XY, Q ≥ Q*(N)) domain.
        _ratio = _gammaRec > 0.0 ? _jRec / _gammaRec : 0.0;
        _gateResidual = Math.Abs(_ratio - _q);
        _gatePass = _xyOk && _protected && _gateResidual < Tol;
    }

    /// <summary>The recovered γ₀ = gap/2. In-regime equals the model γ₀; below Q*(N) it under-recovers
    /// (the slowest mode is an overdamped coherence below the 2γ₀ floor).</summary>
    public double GammaRecovered { get { Ensure(); return _gammaRec; } }

    /// <summary>True iff the band edge IS the gap mode at this (N, J, γ): the shared two-sided regime
    /// flag for both anchors. Below the handover Q_h(N) (= the coherence horizon Q*(N) at N=2,3, just below it
    /// from N=4; CoherenceHorizonWitness) this is false and neither anchor may be
    /// trusted.</summary>
    public bool Protected { get { Ensure(); return _protected; } }

    /// <summary>True iff the configured H is XY (the J-anchor band-edge formula is XY-specific).</summary>
    public bool XyOk { get { Ensure(); return _xyOk; } }

    /// <summary>The recovered J from the coherence hand (XY band-edge inversion; N=2 pulled hand).
    /// Zero when off the XY normalization or below the coherence horizon (not recoverable there).</summary>
    public double JRecovered { get { Ensure(); return _jRec; } }

    /// <summary>The over-determination ratio J_rec/γ₀_rec (should equal Q in the protected XY domain).</summary>
    public double Ratio { get { Ensure(); return _ratio; } }

    /// <summary>The gate residual |Ratio − Q|. Near 0 in-regime; ≈ Q when the gate fires (J_rec → 0).</summary>
    public double GateResidual { get { Ensure(); return _gateResidual; } }

    /// <summary>The gate verdict: PASS iff XY AND protected AND the over-determination holds. A firing
    /// gate is a finding — the spectrum has left the (XY, Q ≥ Q*(N)) domain (a domain detector, not a
    /// falsifier of the inheritance formulas; that needs the real-external-reading mode).</summary>
    public bool GatePass { get { Ensure(); return _gatePass; } }

    /// <summary>The breathing time τ = 1/(2γ₀) (state-free), in lab units once γ₀ is pinned. The +∞ at
    /// γ₀=0 is a "not applicable / undefined" sentinel (a stopped clock has no breath), distinct from the
    /// gate's 0.0 for <see cref="JRecovered"/>/<see cref="Ratio"/>, which is a real collapsed reading (an
    /// overdamped J genuinely tends to 0).</summary>
    public double TauPredicted { get { Ensure(); return _gammaRec > 0.0 ? 1.0 / (2.0 * _gammaRec) : double.PositiveInfinity; } }

    /// <summary>The N=2 Bell+ CΨ peak time t_peak = 1/(4γ₀) (state-class-specific). The NaN for N≠2 is a
    /// "not applicable / undefined" sentinel (no Bell+ peak time outside N=2), distinct from the gate's
    /// 0.0 collapsed readings for <see cref="JRecovered"/>/<see cref="Ratio"/>.</summary>
    public double TPeakPredicted
    {
        get { Ensure(); return Parent.N == 2 && _gammaRec > 0.0 ? 1.0 / (4.0 * _gammaRec) : double.NaN; }
    }

    public string DisplayName => "movement: the seam";

    public string Summary
    {
        get
        {
            Ensure();
            string verdict = _gatePass
                ? $"gate PASS (J_rec/γ₀_rec = {_ratio.ToString("0.###", Inv)} = Q)"
                : $"gate FIRES ({(!_xyOk ? "non-XY" : "Q < Q*(N)")}; residual {_gateResidual.ToString("E2", Inv)})";
            return $"the calibration topology (γ₀ from one external peg): {verdict}; Q = {_q.ToString("0.###", Inv)}, " +
                   $"{(_protected ? "protected" : "OUT OF REGIME")}; " +
                   $"γ-anchor γ₀_rec = gap/2 = {_gammaRec.ToString("0.#####", Inv)} " +
                   $"(model γ₀ = {Parent.Gamma.ToString("0.###", Inv)}).";
        }
    }

    public IEnumerable<IInspectable> Children
    {
        get
        {
            Ensure();
            yield return TaktLens();
            yield return CoherenceHandLens();
            yield return GateLens();
            yield return ChainCollapseLens();
        }
    }

    /// <summary>seam: takt — the γ-anchor. gap = 2γ₀ ⟹ γ₀_rec = gap/2. Two-sided: under-recovers
    /// below the coherence horizon, where the slowest mode is overdamped below the 2γ₀ floor.</summary>
    private InspectableNode TaktLens()
    {
        var p = Parent;
        string body = _protected
            ? $"γ-anchor (the dephasing floor): gap = 2γ₀ = {_gap.ToString("0.#####", Inv)}; " +
              $"γ₀_rec = gap/2 = {_gammaRec.ToString("0.#####", Inv)} (model γ₀ = {p.Gamma.ToString("0.###", Inv)}, " +
              $"residual {Math.Abs(_gammaRec - p.Gamma).ToString("E2", Inv)}). Operational reading: one external " +
              $"rate R [{p.LabUnit}⁻¹] → γ₀ = R/2. Typed parent AbsorptionTheoremClaim."
            : $"γ-anchor OUTSIDE the protected regime (Q = {_q.ToString("0.###", Inv)} < Q_h(N), the handover): the slowest mode is an " +
              $"overdamped coherence below the 2γ₀ floor, so gap/2 = {_gammaRec.ToString("0.#####", Inv)} UNDER-recovers " +
              $"γ₀ = {p.Gamma.ToString("0.###", Inv)}. The γ-anchor is NOT regime-free (it shares the horizon with the " +
              "J-anchor). See CoherenceHorizonClaim.";
        return new InspectableNode("seam: takt", summary: body,
            payload: new InspectablePayload.Real("γ₀_rec", _gammaRec, "0.######"));
    }

    /// <summary>seam: coherence-hand — the J-anchor. ω_mem = J·ρ, the topology band edge (chain
    /// 2cos(π/(N+1)), star √(N−1), ring 2; XY; N=2 pulled hand 2√(J²−γ²)) ⟹ J_rec. XY-guarded: the band
    /// edge is normalization-specific.</summary>
    private InspectableNode CoherenceHandLens()
    {
        var p = Parent;
        string body;
        if (!_xyOk)
            body = $"J-anchor N/A: the band edge J·ρ is XY-specific; under {p.HType} the coherence " +
                   $"hand ω_mem = {_omega.ToString("0.#####", Inv)} ≠ the formula ({_bandEdge.ToString("0.#####", Inv)}), " +
                   "so J is not recoverable (XY-guarded). See ClockHandLadderClaim (the F2bXyChainSpectrum lineage).";
        else if (_protected)
            body = $"J-anchor (the coherence hand): ω_mem = {_omega.ToString("0.#####", Inv)} = " +
                   $"{(p.N == 2 ? "2√(J²−γ²) [pulled hand]" : $"J·ρ (ρ={_rho.ToString("0.###", Inv)})")}; J_rec = {_jRec.ToString("0.#####", Inv)} " +
                   $"(model J = {p.J.ToString("0.###", Inv)}, residual {Math.Abs(_jRec - p.J).ToString("E2", Inv)}). " +
                   "Typed parent ClockHandLadderClaim / F2b.";
        else
            body = $"J-anchor OUTSIDE the protected regime: ω_mem at the gap = {_omega.ToString("0.#####", Inv)} " +
                   $"(the band edge {_bandEdge.ToString("0.#####", Inv)} is no longer the gap mode; an overdamped real " +
                   "mode took it). J not recoverable here. See CoherenceHorizonClaim.";
        return new InspectableNode("seam: coherence-hand", summary: body,
            payload: new InspectablePayload.Real("J_rec", _jRec, "0.######"));
    }

    /// <summary>the gate — the over-determination / domain detector. γ-anchor → γ₀, J-anchor → J,
    /// and the inside-known Q ties them: J_rec/γ₀_rec == Q. Fires when the spectrum leaves the
    /// (XY, Q ≥ Q_h(N), the handover) domain.</summary>
    private InspectableNode GateLens()
    {
        string body;
        if (_gatePass)
            body = $"over-determination PASS: γ-anchor → γ₀ = {_gammaRec.ToString("0.#####", Inv)}, " +
                   $"J-anchor → J = {_jRec.ToString("0.#####", Inv)}, and J_rec/γ₀_rec = {_ratio.ToString("0.#####", Inv)} " +
                   $"= Q = {_q.ToString("0.###", Inv)} (residual {_gateResidual.ToString("E2", Inv)}). The two independent " +
                   "dimensionful seams reconcile through the inside-known Q. (Synthetic peg: in-regime this is exact " +
                   "algebra — the gate's live content is the domain check.)";
        else
        {
            string reason = !_xyOk
                ? $"non-XY normalization ({Parent.HType}: band edge ≠ J·ρ)"
                : _omega < Tol
                    ? "ω_mem ≈ 0: a slower real mode holds the strict gap — either a Q-horizon not yet reached at this Q (raise Q), or, for N≥6 on the star, a structural ceiling; a single-Q reading cannot tell (see inspect --root bandedge / the Q-sweep verifier)"
                    : $"a different mode at the −2γ floor took ω_mem (ω_mem/J = {(_omega / Parent.J).ToString("0.###", Inv)} ≠ ρ = {_rho.ToString("0.###", Inv)}; e.g. the ring-N=4 (2,2) mode at 2√2·J)";
            body = $"over-determination FIRES: J_rec/γ₀_rec = {_ratio.ToString("0.#####", Inv)} ≠ Q = " +
                   $"{_q.ToString("0.###", Inv)} (residual {_gateResidual.ToString("E2", Inv)}). The band edge J·ρ is not the strict gap mode: {reason}. " +
                   "A firing gate is a finding, not a bug — the seam is outside its (XY, protected-topology) regime. " +
                   "(Falsifying a formula or lab units needs the real-external-reading mode, out of scope.)";
        }
        return new InspectableNode("the gate", summary: body,
            payload: new InspectablePayload.Real("gate residual |ratio − Q|", _gateResidual, "0.######"));
    }

    /// <summary>the chain collapse — the payoff. Given one external peg (the takt reading in lab units),
    /// the whole chain above the leaf collapses to lab units. State-free: τ = 1/(2γ₀), ω_mem. State-class
    /// (N=2): t_peak (Bell+) = 1/(4γ₀), and the Bell+/Z final-stay-below crossing time from F25
    /// (K = 0.0374, not a sampled ρ(t) value — the witness stays spectrum-only).</summary>
    private InspectableNode ChainCollapseLens()
    {
        var p = Parent;
        if (!_protected)
            return new InspectableNode("the chain collapse",
                summary: "chain collapse unavailable: γ₀ is not recovered outside the protected regime " +
                         "(the takt reading under-recovers), so no lab-unit pinning is honest here.");
        double tau = 1.0 / (2.0 * _gammaRec);
        string u = p.LabUnit;
        string stateClass = "";
        if (p.N == 2)
        {
            double tPeak = 1.0 / (4.0 * _gammaRec);
            double crossing = KFinalStayBelowCrossingDoseN2 / _gammaRec;
            stateClass = $" State-class (N=2): t_peak (Bell+) = 1/(4γ₀) = {tPeak.ToString("0.###", Inv)} {u}; " +
                         $"Bell+/Z final-stay-below crossing = K/γ₀ = {crossing.ToString("0.###", Inv)} {u} " +
                         $"(K = {KFinalStayBelowCrossingDoseN2.ToString("0.####", Inv)}, F25 closed form, not sampled).";
        }
        return new InspectableNode("the chain collapse",
            summary: $"given one external peg (the takt reading in {u}), the chain above the leaf collapses to lab " +
                     $"units: γ₀ = {_gammaRec.ToString("0.#####", Inv)} {u}⁻¹, J = {_jRec.ToString("0.#####", Inv)} {u}⁻¹. " +
                     $"State-free: τ = 1/(2γ₀) = {tau.ToString("0.###", Inv)} {u}, ω_mem = {_omega.ToString("0.#####", Inv)} {u}⁻¹." +
                     stateClass,
            payload: new InspectablePayload.Real($"τ ({u})", tau, "0.####"));
    }

    public InspectablePayload Payload => InspectablePayload.Empty;
}

/// <summary>Which initial density matrix the Symphony evolves. <see cref="BellPair"/> (default) is
/// Bell+ on sites (0,1) with the rest in |0⟩: the repo's hardware-confirmed ¼-crossing carrier
/// (F25, CΨ(0)=1/3), reproducing the F25 closed form at N=2. <see cref="SingleExcitation"/> is
/// |10…0⟩, one excitation on site 0.</summary>
public enum InitialStateKind
{
    BellPair,
    SingleExcitation,
    /// <summary>The k=1 sine mode Σ_l sin(π(l+1)/(N+1))|1_l⟩ (F67 bonding receiver):
    /// the canonical carrier of the PTF painter protocol.</summary>
    BondingMode,
}
