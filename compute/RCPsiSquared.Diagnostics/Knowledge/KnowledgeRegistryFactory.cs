using RCPsiSquared.Core.ChainSystems;
using RCPsiSquared.Core.Lindblad;
using RCPsiSquared.Diagnostics.F87;
using RCPsiSquared.Diagnostics.Foundation;
using RCPsiSquared.Diagnostics.Ptf;
using RCPsiSquared.Runtime.F1Family;
using RCPsiSquared.Runtime.F71Family;
using RCPsiSquared.Runtime.F86Main;
using RCPsiSquared.Runtime.ObjectManager;
using RCPsiSquared.Runtime.PolarityArchitecture;
using RCPsiSquared.Runtime.Spectrum;

namespace RCPsiSquared.Diagnostics.Knowledge;

/// <summary>Assembles the complete typed-knowledge <see cref="ClaimRegistry"/>: foundations,
/// Pi2 axes, F88b closed form, the F-formula Pi2-Foundation inheritance claims, and the open
/// questions. This is the single source of truth for what is wired into the registry: the CLI
/// <c>knowledge</c> and <c>inspect</c> commands and the wiring-completeness audit test
/// (<c>RegistryWiringAuditTests</c> in RCPsiSquared.Runtime.Tests) all build from here.
///
/// <para>Lives in RCPsiSquared.Diagnostics because that is the lowest project referencing both
/// the Runtime registration extensions (RegisterF1Family, RegisterPi2Family, ...) and the
/// Diagnostics-side F87 registrations (RegisterF87Family, RegisterF87StandardWitnessSet). The
/// CLI sits above it; the audit test reaches it because RCPsiSquared.Runtime.Tests already
/// references RCPsiSquared.Diagnostics.</para></summary>
public static class KnowledgeRegistryFactory
{
    /// <summary>Builds the default registry on an N=5 XY chain at γ₀=0.05, with g_eff set
    /// to 1.74, an Endpoint-scale sample (PolarityInheritanceLink reads 1.703..1.746 at N=5..8). Registration order does not matter
    /// (the builder resolves dependencies topologically); the grouping below reflects the
    /// inheritance structure.</summary>
    public static ClaimRegistry BuildDefault()
    {
        var defaultChain = new ChainSystem(
            N: 5, J: 1.0, GammaZero: 0.05,
            HType: HamiltonianType.XY, Topology: TopologyKind.Chain);
        var gEff = 1.74;   // Endpoint-scale sample g_eff (PolarityInheritanceLink: 1.703..1.746)

        return new ClaimRegistryBuilder()
            // Foundations
            .RegisterF1Family(defaultChain)
            // Chiral K (sibling root to F1 / PolynomialFoundation): K = diag((−1)^ℓ), KHK = −H,
            // AZ class BDI, spectrum inversion E_{N+1−k} = −E_k. Acts at the Hamiltonian level;
            // F1 at the Liouvillian level; neither derives from the other. Wired 2026-05-30 to
            // bring the second mirror into the Object Manager (inspect --claim ChiralKClaim).
            .RegisterChiralK()
            // PTF K₁ chiral mirror (Edge 3 of the PTF chain, 2026-06-10): the site-wise
            // trajectory identity P_i(t; φ_k) = P_i(t; φ_{N+1−k}) (K₁-conjugation + complex
            // conjugation + U(1) sign absorption), of which the EQ-014 Σ f_i mirror law, PTF's
            // only surviving exact law, is the summed corollary. Tier1Derived. Typed parent:
            // ChiralKClaim (the eigenvalue side of the same sublattice chirality, registered
            // directly above). Wired 2026-06-10.
            .RegisterChiralMirrorTrajectoryClaim()
            // K-partner selection rule (the reading-grammar arc's first DERIVED result, 2026-06-12):
            // ⟨ψ_N|V_b|ψ_1⟩ = 0 for every bond defect V_b, a two-line corollary of the parent
            // (K₁ψ_1 = ψ_N from its Step 4; K₁V_bK₁ = −V_b from its Step 1). The carrier never couples
            // to its K-partner through any bond defect, so the DefectDecoder's location dictionary has
            // rank N−2 (machine-exact N = 3..8) and its sign-location ambiguity IS this K-partner null
            // direction. Tier1Derived. Typed parent: ChiralMirrorTrajectoryClaim (registered directly
            // above; both ingredients). Wired 2026-06-12.
            .RegisterKPartnerSelectionRuleClaim()
            // M3 of the reading-grammar arc (2026-06-20): the defect-reading map is spatial-reflection
            // equivariant, M[N−2−b,k] = (−1)^{k−1}M[b,k] exactly, so the sign-location confusability is
            // the closed-form parity-weighted mode sum cos = Σ(−1)^{k−1}w_k. The geometric chain mirror
            // R (i→N−1−j), distinct from MirrorGroupD4's coherence-space ket-flip (a see-also sibling).
            // Tier1Derived. Single typed parent: KPartnerSelectionRuleClaim (registered directly above:
            // it defines M[b,k], the null column, rank N−2). Wired 2026-06-20.
            .RegisterDefectReadingEquivarianceClaim()
            // The empirical Q-instance refinement: the decoder's PAINTED α-dictionary is anti-collinear at every N
            // read (worst signed cos ≤ −0.91 at N = 3, 5..12 over the sites the painters accept, −0.541 at N = 4),
            // cos = 1 − 2w on every mirror pair (w the seesaw's weight), the centre bond at even N mirror-even.
            // Tier2Empirical. Parent: DefectReadingEquivarianceClaim (directly above).
            .RegisterDecoderAntiCollinearitySeesawClaim()
            // F124, the band-edge transition invariant (the reading-grammar arc's frame-theoretic capstone,
            // 2026-06-20): for the open chain's band-edge carrier the full bond-transition matrix
            // M[b,k]=⟨ψ_k|V_b|ψ_1⟩ (all N modes) has ‖M‖_F² + λ_min(MMᵀ) = z = 2 exactly, with ‖M‖_F²=2−E and
            // λ_min=E=(4/(N+1))sin²(π/(N+1)); the non-trivial half λ_min=E is the Dirichlet-edge coupling (an
            // SSH/Peierls edge effect, the bulk telescoping via the conserved envelope Q=c₀²), and the same E is
            // the carrier's degree-weighted-norm deficit from z. Frame reading: {V_bψ_1} a deficient Riesz basis,
            // λ_min=σ_min²=the lower frame bound, kernel = the K-partner ψ_N. Tier1Derived. Two Tier1Derived typed
            // parents: KPartnerSelectionRuleClaim (the kernel = the K-partner; the same M, here completed with the
            // strength column k=1, registered above) + ClockHandLadderClaim (the band edge E₁=2cos(π/(N+1)) the
            // conserved envelope rides on; registered later in this chain, resolved topologically). Live witness:
            // inspect --root transition. Wired 2026-06-20.
            .RegisterBandEdgeTransitionInvariantClaim()
            // The resolution-limit reading of F124 (the optics/signal facet, 2026-06-20): the same transition
            // matrix M read as a bond-recovery inverse problem - lambda_min=E the worst-case reconstruction floor
            // (the lower frame bound), kappa=lambda_max/lambda_min ~ N^2 the noise amplification, the contrast
            // sigma_max/sigma_min=sqrt(kappa) ~ N (a staggered q=pi defect sqrt(kappa) ~ N times harder to
            // localize, matched-filter SNR), the worst direction F124's staggered lambda_min eigenvector (the
            // diffraction limit), the floor sigma_min ~ (N+1)^-3/2 (E*(N+1)^3 -> 4pi^2). One object in three
            // trades (inverse problem / observability Gramian / optics MTF). NOT the decoder's 1.5 alpha-
            // parametrization ambiguity (gate-refuted, separate). Tier1Derived; single parent
            // BandEdgeTransitionInvariantClaim (registered directly above). Live: inspect --root resolution.
            // From the f124_inverse_problem_resolution_seam arc, Stage 0. Wired 2026-06-20.
            .RegisterBandEdgeResolutionLimitClaim()
            .RegisterF71Family(N: defaultChain.N)
            .RegisterPi2Family()
            .RegisterF86Main(gammaZero: defaultChain.GammaZero, gEff: gEff)
            .RegisterF86Extended(gammaZero: defaultChain.GammaZero)
            .RegisterF86Item1Light(N: defaultChain.N, n: 1, gammaZero: defaultChain.GammaZero)
            .RegisterHalfIntegerMirror(N: defaultChain.N)
            // Pi2-axes (Halbierungsleiter, Z₄ memory, operator-space mirror)
            .RegisterPi2DyadicLadder()
            .RegisterPi2I4MemoryLoop()
            .RegisterPi2Involution()
            // F88b closed form (memory side anchors)
            .RegisterF88bPopcountCoherence()
            .RegisterF88bStaticDyadicAnchor()
            .RegisterF88bPopcountPairLens(N: defaultChain.N, np: 1, nq: 2)
            // Operator-space mirror (number-side ↔ operator-side per qubit)
            .RegisterPi2OperatorSpaceMirror()
            // Klein-V₄ {I, D, H, Q_zx} on operator space, acting simply transitively on the
            // palindromizers {Π_Z, Π_Y = Π_Z⁻¹, Π_X, Π_X⁻¹}: the transpose D inverts the Z
            // mirror, H and Q_zx carry the dephasing letter Z to X. Tier1Derived universal N per Welle 12 Tasks 1 + 2 (2026-05-27).
            // Standalone primitive (no ctor parents); consumed by F1-family transfer arguments.
            .RegisterPi2KleinV4DephaseSwapGroup()
            // F114: closed-form sign functional ε(σ) = (−1)^{n_Y(σ) + 1} for D-conjugation
            // action on the H-commutator superoperator L_σ. Tier1Derived; ctor parent is
            // Pi2KleinV4DephaseSwapGroup (uses D from there). Closed 2026-05-27 via the F114
            // ANALYTICAL_FORMULAS.md entry + simulations/m_level_sign_functional_explore.py.
            .RegisterCommutatorDConjugationSign()
            // Spectrum foundation
            .RegisterW1Dispersion(N: defaultChain.N, J: defaultChain.J, gammaZero: defaultChain.GammaZero)
            // Block-decomposition foundation (U(1)×U(1) joint popcount sectors)
            .RegisterSymmetryFamilyInventory()
            .RegisterZGlobalMirrorRefinement()
            .RegisterXGlobalChargeConjugationPairing()
            .RegisterF1PalindromeOrbitPairing()
            .RegisterF92BondAntiPalindromicJSpectralInvariance()
            .RegisterF93DetuningAntiPalindromicSpectralInvariance()
            .RegisterJointPopcountSectors()
            .RegisterLiouvillianBlockSpectrum()
            .RegisterBlockSpectrumPerformanceWitness()
            .RegisterF71MirrorBlockRefinement()
            .RegisterF71BilateralBlockRefinement()
            .RegisterInhomogeneousGammaF71BreakingWitness()
            .RegisterF71AntiPalindromicGammaSpectralInvariance()
            // F86 inheritance + meta-claims
            .RegisterF86PolarityLink()
            .RegisterF86LocalGlobalEpLink()
            .RegisterF86PerF71OrbitObservation()
            // JW light family. Since 2026-06-10 XyJordanWignerModes takes ChiralKClaim
            // (registered above via RegisterChiralK) as its typed parent: the JW dispersion
            // is ChiralKClaim's BDI spectrum inversion ε_{N+1−k} = −ε_k, and the cluster
            // tables downstream are chirally ± paired under the global k-reflection.
            .RegisterF86JordanWignerLight(N: defaultChain.N, n: 1, gammaZero: defaultChain.GammaZero)
            // F87 family + canonical witnesses
            // RegisterF87Family must follow RegisterPi2Family: DissipatorAxisSelectsPolarityClaim
            // resolves PolarityLayerOriginClaim via b.Get<>() at registration-factory time.
            .RegisterF87Family()
            .RegisterF87StandardWitnessSet()
            // F103 §7 diagonal-K (bipartite-chirality) criterion as a registered set-wrapper:
            // a diagonal-cell pair is soft iff its hopping graph is bipartite in the dephasing
            // basis (certified by a chiral K = diag(±1) with KHK = −H). Wraps the 4 canonical
            // F87DiagonalCellBipartiteWitness instances (the witness type itself stays a deferred
            // parameterised type). Typed parents: F87TrichotomyClassification (the F87 verdict the
            // criterion is checked against) + ChiralKClaim (the chiral K, registered above as a
            // sibling root). Tier1Derived (promoted 2026-06-08). Wired 2026-06-05.
            .RegisterF87DiagonalCellBipartiteWitnessSet()
            // F115 windowed hardness: the mask-combinatorial reading of the same diagonal-cell
            // hard/soft line (PROOF_F103 §7.7): a diagonal-cell Mixed pair is hard, from its window floor on, iff its
            // two X/Y window-masks have different (1+x)-adic valuations, one integer test on chains of N >= 2k-2 sites,
            // with a derived obstruction size law min(2W-1, 2k-3). Wraps the WindowedObstructionScan
            // helper; single typed parent F87DiagonalCellBipartiteWitnessSet (F115 is the child mask
            // reading of that §7 diagonal-K criterion). Tier1Derived (verdict rests on the §7.3
            // converse, at any strictly positive rates; promoted 2026-06-08). Wired 2026-06-05.
            .RegisterWindowedHardnessClaim()
            // F87 windowed-converse threshold (Phase B two-reflection spine, 2026-06-09): the
            // Tier1Derived proven core (𝓕=F⊗F, R=I⊗F ⟹ all-odd #A_L/#A_R/#Q parity ⟹ #A≥2ℓ threshold +
            // bipartite⟹soft re-proof + deg-1 positivity). Parent: F87DiagonalCellBipartiteWitnessSet.
            // Registered before the all-γ theorem, which takes this as a parent.
            .RegisterWindowedConverseThresholdClaim()
            // F87 windowed-converse all-γ theorem (Phase B two-reflection theorem 2026-06-09, CLOSED
            // 2026-06-10): every coefficient of the first nonvanishing odd power-sum of M=A+γQ is a
            // Pascal-Gram sum of squares or exactly zero ⟹ p_{m*}(γ)>0 ∀γ>0 ⟹ hard ∀γ>0, upgrading
            // "all but finitely many γ" to "all γ>0". Tier1Derived, NO residual (R-deg retired by the
            // girth dichotomy, R-sign resolved by Pascal-Gram positivity, both 2026-06-10). Two
            // Tier1Derived parents: F87DiagonalCellBipartiteWitnessSet (the §7 diagonal-K criterion) +
            // WindowedConverseThresholdClaim (the spine: #A≥2ℓ + soft re-proof + deg-1 positivity).
            // The F110/F111 promotion gate opened 2026-06-10 (promotions recorded below).
            .RegisterWindowedConverseAllGammaClaim()
            // §7.12 Liouvillian-free soft-certifier as a registered Claim: the certifier tries its scalable
            // strategies (the structured 2-colourings, the site-swap reflection, the per-site routings and
            // the single-site fields) and certifies "soft" if one applies; it never claims hard. The Claim
            // asserts ONLY the settled facts: soundness (each soundness-battery case, XX+XZ among them, soft
            // with a non-bipartite basis-state graph and certified by the routing, is Certified by
            // PalindromeSoftCertifier AND not Hard by the spectral authority PauliPairTrichotomy) and that the
            // last two of the six named ceiling cases, the Z-middle pair XZX+XZY+YZX and YZY+XZY+YZX, are
            // certified by the window-summed routing (F116). Typed parents:
            // F87DiagonalCellBipartiteWitnessSet (the §7 diagonal-K criterion the linear strategy scales,
            // Tier1Derived) + F87TrichotomyClassification (the spectral authority, Tier1Derived).
            // Tier1Candidate (5 ≥ 4 and 5 ≥ 4 inheritance). Wired 2026-06-05.
            .RegisterPalindromeSoftCertifierClaim()
            // Q-pair routing: the Liouvillian-free two-term router as a registered Claim. The
            // non-diagonal counterpart to RegisterF87DiagonalCellBipartiteWitnessSet (which reads
            // the diagonal P1-family case via a chiral K): this classifies any two-term bond
            // bilinear's fate (truly/soft/hard) AND routes its hidden palindrome Q into a letter-
            // based family (P1/Uniform/Alternating/Continuous/None), verified bit-exact vs the
            // spectral authority over all two-term pairs (incl. self-pairs). Typed parents:
            // F87TrichotomyClassification (the authority, Tier1Derived) + F87DiagonalCellBipartite-
            // WitnessSet (the diagonal special case it generalises, Tier1Derived) + Crossover-
            // MirrorSqrtNinetyClaim (the Continuous-family crossover mirror, Tier1Derived).
            // Tier2Empirical (a routing-rule viewpoint; all three parents ≥ child). Wired 2026-06-05.
            .RegisterTwoTermPalindromeRoutingClaim()
            .RegisterF89F87TrulyInheritance()
            .RegisterF89F87BreakPredictionFromF83()
            // The Absorption Theorem (dissipator coefficient 2 = a_0; the eigenmode rate is the
            // γ-weighted light). Its children declare the edge themselves; the ones that name
            // themselves by an F-number are AbsorptionTheoremClaim.FNumberedDirectChildren,
            // pinned against this registry.
            .RegisterAbsorptionTheoremClaim()
            // JDefect light migration (in-between Edge 4, 2026-06-10): the first typed claim
            // living ON a navigator axis (JDefectField, inspect --root between, axis jdefect).
            // Along the J-defect axis the per-mode absorption identity Re λ(δJ) = −2γ·light(v(δJ))
            // is δJ-pointwise, the N+1 kernel modes stay dark (U(1)), and palindrome partners
            // migrate oppositely (light_s + light_f = N pointwise). Tier1Derived as an honest
            // composition of two proven identities. Typed parents: AbsorptionTheoremClaim
            // (registered directly above) + F1PalindromeIdentity (via RegisterF1Family at the top).
            .RegisterJDefectLightMigrationClaim()
            // Vacuum-block reduction (the birth-canal boundary as a Liouville sector, 2026-06-13):
            // the boundary's slowest mode is the odd |1-exc><vac| (0,1) coherence; that sector is an
            // exact invariant sub-block (ket#/bra# bi-grading conserved by H_unit + Z-dephasing) -
            // DERIVED; its N-dim block L_(1,0) = -iQ·h - 2·diag(γ) carries the global slowest across
            // the whole γ-surface at N=5 - VERIFIED bit-exact (SectorReductionWitness vs PostEpFlowField,
            // inspect --root reduction; simulations/gamma/birth_canal_vacuum_block_verifier.py). Flat-γ
            // blindness Re λ = -2γ is analytic at every N. SCOPE N=5; at N>=6 a {0,2}-coherence can
            // win (the birth_canal_horizon_junction arc); V-Effect identity RESOLVED 2026-06-14 = distinct (w = n_diff + Z-shadow). Tier1Derived. Single
            // typed parent AbsorptionTheoremClaim (registered above; the (0,1)-block rate is the
            // absorption law restricted to a conserved sector).
            .RegisterVacuumBlockReductionClaim()
            // F153, the pinning criterion (2026-08-13): a joint-popcount block sits ENTIRELY on its
            // Absorption floor Re λ = −2γ|p−q| exactly when min(p,q) = 0 or max(p,q) = N, which is 4N of
            // the (N+1)² blocks. The (0,1) block registered just above is one of them, which is why its
            // flat-γ blindness is analytic. Tier1Derived. TWO typed parents, and neither alone suffices:
            // AbsorptionTheoremClaim (the floor) and JointPopcountSectors (the grading the 4N is counted
            // in), both registered above.
            .RegisterPinnedBlockFloorClaim()
            // F154: the mirror-balanced compressed-density identity is conditional on C_l=0.
            // N=11 (1,1) supplies a physical mixed-parity obstruction, while a separate
            // simple one-body theorem keeps that block's interval without the identity.
            .RegisterCompressedDensityLocusClaim()
            // Survival mirrors incompleteness (the survival_incompleteness_mirror arc, 2026-06-13):
            // a_0 (2γ, AbsorptionTheorem, = the qubit dim d) and a_2 (C=1/2, the V-Effect/incompleteness,
            // = 1/d) are Pi2-ladder inversion-mirror partners (a_0·a_2 = d·(1/d) = 1). Dynamically the
            // longest-lived mode is the interior incompleteness coherence on the DISPERSIVE ring at even N, the odd
            // ring (read) and the XY chain filling-degenerate and the uniform ZZ chain at its half filling below its handover
            // (the central pair at odd N);
            // the hub-localized central-spin STAR is the boundary counterexample. Tier1Candidate. Typed
            // parents AbsorptionTheoremClaim (registered above) + HalfAsStructuralFixedPointClaim (a_2, the
            // foundation root, constructed fresh). Live witness IncompletenessSurvivorWitness (inspect --root survivor).
            .RegisterSurvivalIncompletenessMirrorClaim()
            // THE STONE (felt_time arc B): the TRAJECTORY-level dual of (A) - the PTF painter closure reads
            // the mode's rate shift on the I/d+eps probe. Parents AbsorptionTheoremClaim + the survivor mirror
            // (just above) + ChiralMirrorTrajectoryClaim, all registered above. Witness: inspect --root stone.
            .RegisterStoneSurvivorClosureClaim()
            // (D) THE CLOSURE FUNCTIONAL (felt_time arc D follow-up): the EIGENVALUE-level dual of the stone -
            // the survivor's first-order bond rate shift dRe(b) ~ (density-mode gradient)^2 (the diffusion
            // Rayleigh quotient, amplitude^2). Parents AbsorptionTheoremClaim + the survivor mirror (just above).
            // Tier1Candidate. Witness: inspect --root gradient.
            .RegisterSurvivorDiffusionGradientClaim()
            // THE DEPHASING-FRONT RENEWAL REPRESENTATION (Tier1Derived, 2026-07-13): the exact solution of
            // the walk in the light, P_n(t) = e^{−Γt}·S_n(t) with the Volterra renewal (★), Γ = 4γ. The single
            // excitation in the light is the clean wave repeatedly caught and released; the j=0 term is the
            // coherent front, the j≥1 halo the incoherent refill, closing to Ŝ(p,z) = 1/(√(z²+a²)−Γ),
            // a = 4J·sin(p/2). Typed home of docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md. Two Tier1Derived
            // typed parents, both registered in this chain: AbsorptionTheoremClaim (the sector rate Γ = 4γ) +
            // F2bXyChainSpectrumPi2Inheritance (the clean propagator / band). Live witness: inspect --root
            // renewal (renewal-vs-RK4, probability conservation, the coherent-front Bessel identity, the Γ=0
            // clean-wave limit, the Haken-Strobl plateau, the I₁ Airy constant).
            .RegisterDephasingFrontRenewalClaim()
            .RegisterF86LEffMirrorAxis()
            // F-formula Pi2-Foundation inheritance claims.
            // F63 + F61 registered first because F1Pi2Inheritance now ctor-takes F61 as
            // its bit_a-twin (2026-05-25 closure of the TrivialNotYetTyped twin slot);
            // F61 in turn takes F63 which takes F38.
            //
            // Welle 7 (2026-05-26) Track A: register the 4 new BitA twin Claims that
            // the BitB siblings (F38, F39, F63, X-Mirror) now take as optional ctor
            // parents. F38BitA / F39BitA / X-Mirror-Z-BitA are standalone (no ctor
            // parents); F63BitAReference is also standalone (F61 link in docstring
            // only, to avoid the F61 → F63 → F61 cycle). All four are Tier1Derived.
            .RegisterF38BitAInvolutionInheritance()
            .RegisterF39DetPiBitAInheritance()
            .RegisterF63BitAReference()
            .RegisterZGlobalEigenstateMirrorBitAInheritance()
            // X-Mirror BitB sibling of Z-Mirror BitA: registered post-Welle-7
            // (originally deferred; the /simplify review surfaced that Z-Mirror BitA
            // was registered without its reciprocating BitB partner, leaving the
            // optional ctor parameter on X-Mirror as dead code). Registering X-Mirror
            // materializes the BitB ↔ BitA twin edge in production.
            .RegisterXGlobalEigenstateMirrorPi2Inheritance()
            .RegisterF38Pi2InvolutionPi2Inheritance()
            .RegisterF63LCommutesPi2Pi2Inheritance()
            .RegisterF61BitAParityPi2Inheritance()
            .RegisterF1Pi2Inheritance()
            .RegisterF49Pi2Inheritance()
            .RegisterF80FactorPi2Inheritance()
            .RegisterF80PiCommutatorAnticommutatorIdentity()
            .RegisterF81Pi2Inheritance()
            .RegisterF91Pi2Inheritance()
            .RegisterF92Pi2Inheritance()
            .RegisterF93Pi2Inheritance()
            .RegisterF86QEpPi2Inheritance()
            .RegisterF86TPeakPi2Inheritance()
            .RegisterF87Pi2Inheritance()
            .RegisterQubitNecessityPi2Inheritance()
            // F121 the qudit partial palindrome (2026-06-11): the dissipator's d>2 partial
            // pairing = symmetric overlap of c_k = d^N·C(N,k)·(d−1)^k under k↔N−k; ceiling
            // Σ d^N·C(N,k)·(d−1)^min(k,N−k), full iff d=2. Parent QubitNecessityPi2Inheritance
            // (registered directly above). Wired 2026-06-11.
            .RegisterQuditPartialPalindromeCeiling()
            // The qudit product-mirror cap (2026-06-11): the operator side of F121. Any
            // per-site mirror W = ⊗q_l intertwining W·L_D = (−L_D − 2Nγ)·W carries one lit grade
            // c ∈ {0, 1, 2} per site and pairs ≤ P(d, N) = max_m (2d)^(N−2m)·(d³ − d²)^m coherences,
            // = (2d)^N for d ≤ 5 (above it from d = 6: 180 > 144 at N = 2); full ⟺ d² − 2d = 0 ⟺
            // d = 2, the trunk's third appearance. Π_d(ρ) = ρᵀ·Shift^{⊗N} attains (2d)^N exactly on
            // the shift-aligned subspace; ⟨Π_d, D⟩ ≅ Z_d ≀ Z₂ of order 2d² (D₄ at d = 2). Parents
            // QuditPartialPalindromeCeiling (line above) + QubitNecessityPi2Inheritance.
            // Wired 2026-06-11.
            .RegisterQuditProductMirrorCap()
            // The qudit mirror-protection scaling law (2026-06-17): the corollary of the cap that the
            // palindrome-protected fraction is P(d, N) / d^{2N} = (2/d)^N for d ≤ 5, the N-th power of
            // 2/d, and = 1 only at the qubit d = 2 (the unique
            // full-mirror dimension; the trunk root d² − 2d = 0). Complementary qutrit finding: the
            // decay rates 2γ·Hamming and the structural ceiling 4/N are d-independent. Single parent
            // QuditProductMirrorCap (line above). Live witness: QuditMirrorProtectionWitness
            // (inspect --root protection). Wired 2026-06-17.
            .RegisterQuditMirrorProtectionScalingClaim()
            // The eigenvector holonomy around the (1,2)-block defective seed (2026-07-07): the mod-4
            // memory loop i⁴=1 (M₁ eigenvalues ±i, M₂=−I, M₄=I), the eigenVECTOR-phase companion of the
            // eigenVALUE swap (Numerics/Monodromy). Leaf claim, no typed parents. Live witness:
            // SeedHolonomyWitness (inspect --root holonomy). Wired 2026-07-07.
            .RegisterSeedHolonomy()
            .RegisterF1T1AmplitudeDampingPi2Inheritance()
            .RegisterF5DepolarizingErrorPi2Inheritance()
            .RegisterDickeSuperpositionQuarterPi2Inheritance()
            .RegisterF39DetPiPi2Inheritance()
            .RegisterF49bCenteredDissipatorPi2Inheritance()
            // F38 / F63 / F61 hoisted up (see above), required by F1Pi2Inheritance
            .RegisterF49cShadowCrossingPi2Inheritance()
            .RegisterF25CPsiBellPlusPi2Inheritance()
            .RegisterCpsiEnvelopeTheoremClaim()
            .RegisterF57DwellTimeQuarterPi2Inheritance()
            .RegisterF66PoleModesPi2Inheritance()
            .RegisterF77MmSaturationPi2Inheritance()
            .RegisterF60GhzBornBelowFoldPi2Inheritance()
            .RegisterF83AntiFractionPi2Inheritance()
            // F81/F115 connector: needs both F83 (anti-fraction, just above) and WindowedHardnessClaim
            // (registered earlier) present first.
            .RegisterAntiFractionObstructionOrthogonalityClaim()
            // two-blind-spots connector: needs F89 (registered earlier) and the F115 connector (line above).
            .RegisterAntiFractionTwoBlindSpots()
            .RegisterF71MirrorSymmetryPi2Inheritance()
            .RegisterF75MirrorPairMiPi2Inheritance()
            .RegisterF76TDecayMirrorPairMiPi2Inheritance()
            .RegisterF62WStateBornBelowFoldPi2Inheritance()
            .RegisterF70DeltaNSelectionRulePi2Inheritance()
            .RegisterF72BlockDiagonalPurityPi2Inheritance()
            .RegisterF73SpatialSumPurityClosurePi2Inheritance()
            .RegisterF89TopologyOrbitClosure()
            .RegisterF89F88aKleinPpAnchor()
            .RegisterF89AdditiveIdentityClaim()
            .RegisterF89PathKVacSeParsevalClaim()
            .RegisterF89Path2CardanoClaim()
            .RegisterF89PathKAtLockMechanismClaim()
            .RegisterF89UnifiedFaClosedFormClaim()
            .RegisterF89AmplitudeLayer()
            .RegisterF89Path3SeDeFactorisationClaim()
            .RegisterF89Path3OcticEpClaim()
            .RegisterF89Path3OcticGaloisClaim()
            .RegisterF89BranchLocusPalindromeClaim()
            // F89d cross-fold similarity (Move 4 of the diabolic_over_higher_n arc, 2026-06-30): the
            // (SE,DE)=(w1,w2) <-> (SE,w_{N-2})=(w1,N-2) fold is an EXACT antiunitary similarity at the matrix
            // level, L(1,N-2)(qbar) = -P conj(L(1,2)(q)) P^T - 2N I (machine zero, N=4..9, all q), upgrading the
            // branch-locus palindrome's spectrum match to a Jordan-preserving similarity, so every diabolic
            // pairs across the fold with identical character + gap. Two Tier1Derived parents, both registered
            // above: F1PalindromeIdentity (the mirror, via RegisterF1Family) + F89BranchLocusPalindromeClaim
            // (the spectrum-level fold, directly above). Live: inspect --root crossfold.
            .RegisterF89CrossFoldSimilarityClaim()
            // The bipartite gauge criterion (F151, 2026-08-10): D = diag((-1)^(sigma(a)+sigma(b))) conjugates
            // every block to L(-q) exactly, and commutes with the site reflection iff (p+q)(N-1) is even, which
            // is what makes a block's R-sectors conjugation-closed real families on that parity. Completes the
            // section-7 grading clause its parent carries ("up to a block-global sign", never saying when the
            // sign is -1) and subsumes the path-k odd-N effect. Live: inspect --root gauge.
            .RegisterBipartiteGaugeCriterionClaim()
            // The fold checkerboard (F150, 2026-08-12): on a block fixed by EITHER fold leg, the bare leg's
            // determinant identity forces the coefficient support parity j+k = d (mod 2), whose corollary is that
            // disc_Lambda(F_res) is even in q and therefore real. Two Tier1Derived parents, both directly above:
            // the fold lattice (the leg) and the bipartite gauge (the Delta=0 scope, and the character that
            // decides whether the odd-j cells are occupied; NOT the q-side antiparity, which is Y1).
            .RegisterFoldCheckerboardParityClaim()
            // Spectator intertwiner (Theorem B of PROOF_CODIM1_BY_ADDITIVITY, 2026-07-02): the site-summed
            // spectator W(rho) = Sum_l c_l†·rho·c_l (JW strings included) is an EXACT part-by-part intertwiner of
            // the XY + Z-dephasing Liouvillian for any quadratic particle-conserving H and any site-dependent
            // gamma_j, block-shifting (p,q̃)→(p+1,q̃+1) and transporting Jordan chains whenever Wx₁ ≠ 0 (injective
            // on the climbing rung, sigma_min = √2 at N=5, gate machine zero). Parents: F89CrossFoldSimilarityClaim
            // (directly above) + AbsorptionTheoremClaim (registered earlier), both Tier1Derived. The theorem behind
            // the multi-sector verdict's byte-identical shared lambda; gate SpectatorIntertwinerGateTests (SLOW_MSM).
            .RegisterSpectatorIntertwinerClaim()
            // Sideways spin ladder (the sideways_spin_ladder open arc, measured 2026-08-07, typed
            // 2026-08-09): S⁺(ρ) = Σ_l (−1)^l c_l†·ρ·c_l† (§6's V with the stagger restored = F142's spin
            // raising) intertwines L exactly for Σ-odd real-symmetric pure hopping and any γ_l; preserves
            // p+q̃ (the parity fact behind §6 item (ii)); the F125 fold family = the two S⁺ chain interiors
            // at p+q̃ = N∓1, spin ℓ = (N−3)/2 per chain, S⁺ transport norms = Clebsch-Gordan coefficients
            // (measured N=5,7,9, the N=9 walk via LU shift-invert; the η chains inferred from the count).
            // Parent: SpectatorIntertwinerClaim (directly above), Tier1Derived; this claim Tier1Candidate
            // (the multiplet half is measured, not derived). Gates SidewaysSpinLadderGateTests (SIDEWAYS +
            // SLOW_SIDEWAYS) + SidewaysSpinLadderSparseTests (SLOW_SIDEWAYS9, the N=9 walk) +
            // simulations/eta_ladder_chain.py; live: inspect --root sideways.
            .RegisterSidewaysSpinLadderClaim()
            // Endpoint-nullity surplus theorem (2026-07-04): r(0+) - r(inf) = N - 1 for every odd N on the
            // (1,2) block, via (N2) the -2 rung = N-1 paths of N vertices, (FF) nullity(C) = the fusion-resonance
            // count, and (N1') the ordering-sector theorem (K6 = three no-passing sectors, each gauged to -H3;
            // spec(K6) = 3 x {-(la+lb+lc)}; D = 0 by cyclotomic integrality). Parents: AbsorptionTheoremClaim
            // (the -2/-6 rung diagonal) + ChiralKClaim (the pairing behind the 3-to-1 bijection), both
            // Tier1Derived. Finite-q existence also needs literal drop; Jordan character needs its own gate.
            // Live: inspect --root seedcount; verifier simulations/seed_existence_nullity_check.py.
            .RegisterSeedExistenceCountingClaim()
            .RegisterBetaExoticPerNExclusionClaim()
            // F127 (2026-07-14): the cross-triple orthogonality, proof grade over Q(i); the
            // grid+CRT wall + the symbolic assembly (D); Tier1Candidate (code-trust caveat).
            // Live: inspect --root crosstriple; wall: simulations/grid_proof_sweep.py --assert.
            .RegisterCrossTripleOrthogonalityClaim()
            // The label layer, typed 2026-07-05 as WatchedLetterRoutingClaim, renamed 2026-08-09
            // (the sender arc): the dephasing routes by the letter it holds --
            // L_P(S) = -2g*n_anti(S,P)*S, one shared eigenbasis with three letter-routed price lists; only
            // the identity is free under every held letter. The exact core of docs/quantum
            // LABELS_TRANSLATED s2 / DEPHASING_TRANSLATED s4;
            // the Tier-4 canvas reading rides as prose children, never promoted. Parents:
            // AbsorptionTheoremClaim (the price list) + Pi2KleinV4DephaseSwapGroup (Q_zx, Q_yx: the Z-X swap), both
            // Tier1Derived. Live: inspect --root label (HeldLetterRoutingWitness).
            .RegisterHeldLetterRoutingClaim()
            // The record laws, typed (2026-07-19): F135 (who records is the parity arithmetic of
            // the watcher ratios; the pair reduction = the Absorption substrate on a pair page) and
            // F136 (which operator is the shared-neighborhood parity: all even + write bond ->
            // pointer, all odd -> Bell with the letter alternating on the dresser count, mixed ->
            // dark; Bell pays both sites, pointer only the witness; fully-witnessed worlds = stars
            // + K_N, girth >= 5 + leafless = dark). Parents: AbsorptionTheoremClaim -> F135 -> F136.
            // Live: inspect --root record (RecordLawWitness, closed form vs full state).
            .RegisterRecordParityLawClaim()
            .RegisterRecordLetterLawClaim()
            // The R90 frozen divisor, typed (2026-07-25): F140. On F91's mirror-balanced (anti-palindromic)
            // locus the single-excitation corner block holds lambda = -4*gbar with multiplicity at
            // least floor(N/2) at EVERY coupling, and, for gbar != 0, exactly floor(N/2) for all but
            // finitely many J (at J = 0 it doubles; at gbar = 0, which the locus permits because it
            // never asks the rates to be positive, the count is N: proved as a lower bound by the
            // same index, and measured equal at every coupling sampled); one frozen mode per
            // balanced pair on the taxed stratum, one per site on the other. No symmetry is behind
            // it: the cell mirror tauQ fixes 2*floor(N/2) anti-diagonal cells, an involution's even
            // rooms exceed its odd rooms by exactly its fixed count, an odd operator must overflow,
            // and the even diagonal pairs tax half of the surplus away. The four corners p,q in
            // {1, N-1} carry, the root picked by gamma-fold parity, and on the HEISENBERG chain, on the
            // census profile, nothing else does (at the uniform point the orbit sums T_2 and T_{N-2}
            // carry the roots further; the confinement is the ZZ term's quarticity, not a diagonal on h;
            // on XY the same root spreads at the same multiplicity along an exact ladder, found in
            // this typing); partial balance yields nothing on either chain. Parents: F71AntiPalindromicGammaSpectralInvariance (the locus) +
            // JointPopcountSectors (the block decomposition the corner presupposes), both above.
            // Live: inspect --root divisor (FrozenDivisorWitness, exact GF(p) ranks, no eigensolver).
            .RegisterFrozenDivisorClaim()
            // F143, the seed rung in closed form (Tier 1 derived, 2026-08-14): at the seed of the frozen
            // band the surviving operator is the Gram matrix G = W^2 of squared mode amplitudes, and it
            // equals (1/M)*(ones*ones^T + (I + R)/2) with M = N+1 the DST-I transform length and R the
            // chiral mode involution a -> M - a, so spec(G) = {0 with multiplicity floor(N/2), 1/M with
            // multiplicity ceil(N/2) - 1, 1 simple}, the kernel exactly the R-ODD sector. The gap 1/M
            // closes only linearly in N, which is the moat a numeric rank read lives on. 2M*G is an
            // INTEGER matrix, so the whole spectrum is certified in long arithmetic with no eigensolver
            // and no tolerance; the single measured statement is that the sines produce that matrix.
            // Fences: UNIFORM hopping (the involution survives bond disorder, the closed form does not)
            // and the OPEN XY chain (on the Heisenberg chain k -> N - k is not an involution on the
            // modes 0..N-1, so there is no mode-chiral-odd sector; the two numbers still carry at M = N).
            // Parents: ChiralKClaim (the involution, registered above) + FrozenDivisorClaim (the
            // floor(N/2) count and the modulus, whose PROOF_R90_FROZEN_DIVISOR Lemma 5 is the same matrix
            // for both chains, five days before F143 was minted). Neither alone gives the statement.
            // Live: inspect --root seedrung (SeedRungGramWitness).
            .RegisterSeedRungGramClaim()
            // F170, the XY ring's frozen band at odd N (Tier 1 derived, 2026-11-04): every diagonal rung
            // carries the frozen root -4*gbar floor(N/2) times generically on the R90 locus and N - 1 times
            // at the uniform point for all but finitely many J, because each rung of the spin ring is a
            // fixed-flux ring (wrap sign
            // (-1)^(p-1)), the eta ladder commutes there, and at odd N no two plane-wave momenta add up
            // to pi, so nothing new is seeded above the bottom rung. Parents: FrozenDivisorClaim (the
            // corner floor only, its proof valid on both fixed-flux rings; the exact count is the proof's
            // Proposition 6) + SpectatorIntertwinerClaim (the ladder W and its reverse, the lowest-weight
            // map; the ring parity itself is PROOF_CODIM1_BY_ADDITIVITY section 5, untyped). Live: inspect --root ringband (RingFrozenBandWitness,
            // exact GF(p) ranks on blocks cut by PerBlockLiouvillianBuilder from a Pauli spin ring).
            .RegisterRingFrozenBandClaim()
            // F171, the grey rooms inside the coloured blocks (Tier 1 derived, 2026-11-06): under Z dephasing at
            // one rate on every site the η ladder Φ and the spin ladder S⁻ carry every boundary block (k, 0) of the
            // XY chain one-to-one into every block (p, q) whose Hamming window holds k, a grey room of dimension
            // C(N, k) at −2γk on which the motion comes through whole; the block (1, 1) of the uniform open chain
            // holds exactly C(N, 2) + 1; on the rings the flux the particle number sets decides which images are
            // proved kept (even ring: even k, and at odd k exactly when the bra's hop across the wrap bond keeps
            // it, which at N = 4, 6, 8 it does only in a corner; odd ring: from a corner by the ladder of k's
            // parity, the rest measured lost at N = 3, 5, 7, not proved). Parents: SpectatorIntertwinerClaim (Φ,
            // F125's W, the η ladder with its exact intertwining) + PinnedBlockFloorClaim (the boundary blocks
            // grey as wholes, F153, and the window) + ChiralKClaim (the spectrum inversion behind the (1, 1)
            // count) + FrozenDivisorClaim (the involution U of R90 section 9.1 whose odd half is the distance-2
            // image in (1, 1)) + RingFrozenBandClaim (Lemma 1, the flux the particle number sets on the spin
            // ring). The spin ladder's Lemma 2.3 of PROOF_FROZEN_BAND_SO4 carries no typed Tier-1-derived claim:
            // SidewaysSpinLadderClaim holds it beside a measured multiplet half and is tiered Candidate for that
            // half, adjacent and not a parent. Live: inspect --root greyroom (GreyRoomLadderImagesWitness: the
            // committed ladders BuildW and BuildSPlus on blocks cut by PerBlockLiouvillianBuilder, exact
            // intertwining identities, exact losses by rank, GF(p) upper bounds for the room).
            .RegisterGreyRoomLadderImagesClaim()
            // The centre line at one lit seat (2026-12-12, experiments/seats/THE_CENTRE_LINE_AT_ONE_SEAT.md): the blind
            // modes' occupations on ket and bra commute with L, so the spectrum is 4^blind copies of the seat's Krylov
            // chain (lit at its end), and below the first broken pair, at even Krylov dimension m, the half-sum's
            // pinned modes, one component, ride F142's ladders into
            // (m/2+1)² blocks. Parents: SeatCutBlindnessClaim (F157) + GreyRoomLadderImagesClaim (the transport) +
            // ChiralKClaim (the sublattice sign). Live: inspect --root litseat.
            .RegisterOneLitSeatKrylovChainClaim()
            .RegisterF89OcticMonodromyClaim()
            // Multi-sector monodromy verdict (the sectorbraid arc, 2026-07-01): is the S_8 braid the (1,2) octic
            // carries LOCALIZED to (1,2) or SHARED across the joint-popcount sectors? N-dependent -- CONFINED to
            // the D_4 orbit at N=4 (dense core braid-free), SPREADS to a 12-sector diamond at N=5 (two cross-fold
            // families sharing a byte-identical lambda, incl. the dense core (2,2)). Parents: F89OcticMonodromyClaim
            // (the braid) + F89CrossFoldSimilarityClaim (F89d, whose N=4 self-fold is the confinement), both above.
            // Live: inspect --root sectorbraid.
            .RegisterMultiSectorMonodromyVerdictClaim()
            .RegisterF89MonodromyMirrorClaim()
            .RegisterF89PathKHbMixedDegreesClaim()
            .RegisterF90F86C2BridgeIdentity()
            .RegisterF82T1AmplitudeDampingPi2Inheritance()
            .RegisterF84ThermalAmplitudeDampingPi2Inheritance()
            .RegisterF85KBodyFChainPi2Inheritance()
            .RegisterF65XxChainSpectrumPi2Inheritance()
            .RegisterF67BondingBellPairPi2Inheritance()
            .RegisterF68PalindromicPartnerPi2Inheritance()
            .RegisterF50WeightOneDegeneracyPi2Inheritance()
            .RegisterF69GhzWSexticAboveFoldPi2Inheritance()
            .RegisterF44AlgebraicPairRateLogIdentityPi2Inheritance()
            .RegisterF23XorDrainVanishingFractionPi2Inheritance()
            .RegisterF41PalindromicTimePi2Inheritance()
            .RegisterF43BandSffPairingPi2Inheritance()
            .RegisterF33ExactN3DecayRatesPi2Inheritance()
            .RegisterF4StationaryModeCountPi2Inheritance()
            .RegisterF55UniversalAbsorptionDosePi2Inheritance()
            .RegisterF64CavityModeExposurePi2Inheritance()
            .RegisterF2W1DispersionPi2Inheritance()
            .RegisterF2bXyChainSpectrumPi2Inheritance()
            .RegisterF3DecayRateBoundsPi2Inheritance()
            .RegisterF74ChromaticityPi2Inheritance()
            .RegisterF78SingleBodyMAdditivePi2Inheritance()
            .RegisterF79TwoBodyPi2BlockPi2Inheritance()
            .RegisterF56CriticalSlowingPi2Inheritance()
            .RegisterF86F71MirrorPi2Inheritance()
            .RegisterPolynomialDiscriminantAnchor()
            .RegisterF26CPsiPauliChannelsPi2Inheritance()
            .RegisterF94BornDeviationFourThirds()
            .RegisterF95AngleAtQuadraticZero()
            // TransitionBridgeF95SiblingClaim compares two distinct positive-b quadratic applications:
            // z_rec at b=½ and the genuine F86 z_decay=-lambda polynomial at b=4γ₀. Within F86,
            // the two angle evaluations agree within the declared floating tolerance; no object
            // identity follows. FRAGILE_BRIDGE's separate threshold (two qubits per chain) is
            // generically its own EP2 on the real γ axis (two eigenvalues on the imaginary axis meet
            // at zero decay; at five exact couplings the threshold is zero instead, with no EP) and
            // is not this quadratic. Parent F95.
            // Wired 2026-06-03.
            .RegisterTransitionBridgeF95SiblingClaim()
            // Crossover mirror = √(NinetyDegreeMirror): the local XZ+YZ / ZX+ZY mirror is the
            // canonical Π turned by HALF the 90° angle-anchor (S=M·Π⁻¹ turns the light plane 135°, a 45° magnitude,
            // S_light²=σ_x↔σ_y 90° bit-exact). The per-site-conjugation face of the same 90° as
            // F95/F91. Tier1Candidate; parent NinetyDegreeMirrorMemoryClaim via RegisterPi2Family.
            // Wired 2026-06-02.
            .RegisterCrossoverMirrorSqrtNinetyClaim()
            .RegisterF96BornSubdominantSlopes()
            .RegisterF97CardioidHalfFixedPoint()
            .RegisterF1DepolResidualClosedFormPi2Inheritance()
            .RegisterKIntermediateAsymptoteQuarterInheritance()
            .RegisterCanonicalTrigAnchorPi2Inheritance()
            .RegisterTwoReadingsClaim()
            .RegisterUniversalCarrierClaim()
            .RegisterPi2KleinBilinearTable()
            .RegisterLindbladAbsorptionMatchAtSixtyDegreesClaim()
            .RegisterC2BareDoubledPtfClosedForm()
            // The exact free-two-qubit approach family CΨ(α,t)=w₀e^(−4γt)+w₁e^(−12γt).
            // Its two typed parents are AbsorptionTheoremClaim (n_diff=2 gives f=e^(−4γt) to every nonzero member;
            // at s=0 both weights vanish) and F25CPsiBellPlusPi2Inheritance (the exact Bell+ member s=1). The matching C2 3:1
            // ratio and algebra/dynamics language are prose comparisons, not ancestry edges.
            // Tier1Derived; implemented by Diagnostics OddHarmonicApproach / ApproachFamilyField.
            .RegisterApproachFamilyCarrierClaim()
            // The two clocks (Tier1Derived; landed 2026-06-12, graduated 2026-06-16 when the chain
            // gap-dominance was proven, PROOF_CHAIN_GAP_DOMINANCE): the Symphony clock node's coherence
            // hand ω_mem = 2J·cos(π/(N+1)) is, for N≥3, the F2b band edge and is γ-protected
            // (the |vac⟩⟨ψ_k| modes are simultaneous L_D/L_H eigenoperators, eigenvalue −2γ from
            // the Absorption Theorem + iE_k from F2b), so γ moves the Takt hand (2γ) but not the
            // coherence hand; the N≥3 γ-protection IS the Universal Carrier's inside-invisibility
            // read from the other side. N=2 is γ-pulled to 2√(J²−γ²), stopping at the EP Q=1.
            // Live: inspect --root clock. ClockHandLadderClaim: three typed parents, all registered
            // earlier in this chain: .RegisterF2bXyChainSpectrumPi2Inheritance() (the band edge),
            // .RegisterAbsorptionTheoremClaim() (the −2γ), .RegisterUniversalCarrierClaim()
            // (carrier-blindness), all resolved by build time.
            .RegisterClockHandLadderClaim()
            // The topology band edge (Tier1Derived since 2026-06-16): the XY single-excitation band edge =
            // J × the hopping graph's adjacency spectral radius ρ (chain 2cos(π/(N+1)), star √(N−1),
            // ring 2), generalizing the chain-only F2b band edge to any topology (the Im/L_H side). The
            // Re=−2γ floor (the band-edge coherence has n_XY=1) is the Absorption Theorem, cited not
            // re-derived. Two typed parents, both registered earlier in this chain: ClockHandLadderClaim
            // (the chain instance, directly above) + AbsorptionTheoremClaim (the floor). Gap-dominance is
            // witnessed (inspect --root bandedge), not separately claimed. Tier1Derived: the parent
            // ClockHandLadderClaim graduated 2026-06-16 (PROOF_CHAIN_GAP_DOMINANCE), lifting the
            // inherited cap.
            .RegisterTopologyBandEdgeClaim()
            // The coherence horizon Q*(N) (Tier1Derived since 2026-07-19, the ring-seam open piece
            // resolved by the reviewed PROOF_RING_HANDOVER_SLOPE; landed 2026-06-12): the EP Q*(N) = 1/√2/1.87874/2.37367
            // for N=2..5 (the single-excitation pair coalesces); the Q below which the slowest non-zero mode of the
            // full Liouvillian stops oscillating (the clock's takeover) is the handover Q_h = 1/√2/1.87854/2.37217,
            // equal to the EP at N=2,3 only and below it from N=4 by the trace dressing ((2w2−1)/c)². Both are
            // readings of the dephasing side; what the Hückel matrix supplies is the HAMILTONIAN, exactly (the
            // single-excitation block IS that matrix at α=0, β=J, residual 0.0), and a STATIC Frost or Hückel
            // spectrum holds no threshold to compare a ladder against; that is a fact about the construction and
            // not about a molecule (a threshold read off the Hückel side's OWN dephasing extension is untested
            // here rather than non-existent), the load-bearing statement being that no independent chemistry
            // computation was ever on the other side of that comparison. N=2 (Q*=1) is the EP
            // itself. The mode that coalesces at Q*(N) is the {0,2}-coherence
            // (population/antisymmetric block) at ALL N=2..5, a genuine √-EP (phase rigidity r→0; corrected
            // 2026-06-13); the band edge 2cos(π/(N+1)) is the co-located γ-protected survivor, not the freezer
            // (no bifurcation at N=4; the pair's weights are ½/½ and the EP on the floor at N=2,3 only). Closed form: 1, √2
            // exactly at N=2,3 (a clean 2×2), transcendental from N=4, slope 2/π derived. Live: inspect --root
            // horizon. Two typed parents,
            // both registered in this chain: ClockHandLadderClaim (the clock's Q-floor made exact,
            // directly above) + F2bXyChainSpectrumPi2Inheritance (the band edge, registered earlier in this chain).
            .RegisterCoherenceHorizonClaim()
            // The handover Q = the F50-floor condition (chain = the horizon's floor crossing, at Q*(N) for N = 2, 3 and just
            // below it from N = 4; even ring = a distinct (2,2) level
            // crossing). Parents AbsorptionTheoremClaim (the -2g<n_XY> rate, registered above), F50WeightOne-
            // DegeneracyPi2Inheritance (the floor =1, above), CoherenceHorizonClaim (the chain solution, directly
            // above). Live witness: IncompletenessSurvivorWitness handover node (inspect --root survivor).
            .RegisterHandoverFloorClaim()
            // F50 at exceptional couplings (2026-10-07): the count is the weight-1 commutant's off a FINITE set E(N, G) of γ/J, the
            // positive roots of det(B_pp + 2γ) on the diagonal joint-popcount blocks; on E it is exceeded. Four
            // typed parents: AbsorptionTheoremClaim (the floor), F50WeightOneDegeneracyPi2Inheritance (the count),
            // JointPopcountSectors (the grading), TwoByTwoExceptionalPointClaim (the (1,1) pair at N = 2). Live: inspect --root exceptional.
            .RegisterExceptionalCouplingSetClaim()
            // The structural ceiling (Tier1Derived, 2026-06-16, F122): the high-Q gap-rate closed forms
            // g2(K_N)=4/N, g2(star_N)=4/(N−1), g2(K_4)=2−2/√3 — the darkest [H,A]=0 coherence in the largest
            // degenerate single-particle level (the Re-side ceiling companion of TopologyBandEdgeClaim's J·ρ
            // band edge). Single typed parent AbsorptionTheoremClaim (the g2=⟨n_XY⟩ floor, registered above);
            // NOT the Tier1Candidate band-edge claim (the forms are dimensionless, depend only on the
            // Absorption Theorem + commutant linear algebra). Live witness: StructuralCeilingWitness
            // (inspect --root ceiling).
            .RegisterStructuralCeilingClaim()
            // The second clock's regime map (Tier1Derived since 2026-07-19; landed 2026-06-16, "the stitch"): the {0,2}/half-filling
            // coherence (the second clock) is ONE mode whose regime is selected by the single-particle band via
            // two knobs — knob 1 (degeneracy m) → the high-Q ceiling 4/(m+1) (below the −2γ floor iff m≥4), knob 2
            // (dispersion) → the low-Q character (sharp √-EP coherence horizon on a dispersive band, only
            // asymptotic protection on a flat one). It stitches CoherenceHorizonClaim (the EP regime) +
            // StructuralCeilingClaim (the CEILING regime, 4/(m+1) the bridge) + the star-no-horizon (GRADUAL) into
            // one node. Two typed parents = the two regimes, both registered above: CoherenceHorizonClaim +
            // StructuralCeilingClaim (both Tier1Derived). Gate-verified 15/15
            // (simulations/spectral/second_clock_regime_axis.py); live N=4 full-Liouvillian gate (inspect --root secondclock).
            .RegisterSecondClockRegimeClaim()
            // The star's frozen seam (Tier1Candidate, 2026-06-18): on the star the longest-lived coherence never
            // un-freezes — its survivor is the darkest [H,A]=0 commutant (1,1) coherence (frozen by living in the
            // ad_H kernel), the survivor exactly when it undercuts the −2γ floor, i.e. g2=4/(N−1)≤1 (N≥5). N=4
            // (4/3>1) un-freezes (the band edge wins, the (2,2)/K₄ outlier). The third member of the trichotomy
            // chain(SE-EP un-freeze)/ring(frozen level crossing)/star(frozen commutant); the structural ceiling
            // read dynamically. Two typed parents, both registered above: StructuralCeilingClaim (Tier1Derived,
            // the g2 threshold + the commutant mechanism) + SecondClockRegimeClaim (Tier1Derived, the regime
            // map it sharpens). No longer parent-capped since 2026-07-19; stays Tier1Candidate on its own
            // standing (the all-Q survivor statement is gate-verified N=4..8, not proven for general N).
            // Gate-verified N=4..8 (simulations/spectral/star_frozen_seam.py); live
            // inspect --root starseam.
            .RegisterStarFrozenSeamClaim()
            // The Niven root (Tier1Derived, 2026-06-17): Niven's theorem on the SE cyclotomic angle π/(N+1)
            // is the number-theoretic ceiling on the cyclotomic forms, with three faces.
            // RE is the uniform open XX chain with one dephased endpoint: a_k = (4/(N+1))·sin²(kπ/(N+1)),
            // α_k^full = γ₀·a_k + O(γ₀³/J²), and α_k^full/γ₀ = a_k + O((γ₀/J)²). Its first-order-in-γ₀/J H-eigenmode
            // rate-comb coefficients are rational iff N+1 ∈ {1,2,3,4,6} (F65/F99): exact Niven rationality belongs to the first-order coefficient comb.
            // At finite γ₀/J the relative full-L rate shift is O((γ₀/J)²),
            // equivalently the absolute shift δα_k = O(γ₀³/J²), so no exact finite-γ₀/J full-L rationality is claimed.
            // IM is the band edge (degree at most 2 iff N≤5: rational iff N≤2 and quadratic surd exactly for
            // N∈{3,4,5}, namely √2/φ/√3; degree φ_euler(2(N+1))/2), F6 the Q-edge gain (golden at N=5;
            // historical alias: V-Effect gain).
            // N=4 = first golden on both SE faces (band edge = φ = 2cos(π/5)). Two Tier1Derived typed parents,
            // both registered above: TopologyBandEdgeClaim (the IM-face) + F65XxChainSpectrumPi2Inheritance (the
            // RE-face first-order comb). Gate-first sympy-exact verifier simulations/spectral/niven_rationality_root.py; live witness
            // NivenRationalityRootWitness (inspect --root niven). Folds the n3_special_cases arc's number-theoretic root.
            .RegisterNivenRationalityRootClaim()
            .RegisterF86HwhmClosedFormClaim()
            .RegisterIbmBlockCpsiHardwareTable()
            .RegisterPolarityPairQPeakDecompositionClaim()
            // Cubic3-axis (Stage 2b): the 8-cell Z₂³ decomposition (bit_a, bit_b, y_par).
            // First Cubic3-axis Claim; PolarityCubeMap's Cubic3Claims grows from 0 to 1.
            // Structural anchor for F87 Z₂³ refinement work (F103/F105/F106). Must be
            // registered BEFORE every YParity-axis Claim below because Welle 7 wired
            // those Claims to take KleinEightCellClaim as a typed ctor parent (2026-05-26),
            // formalising the Klein2 → Cubic3 → YParity inheritance chain.
            .RegisterKleinEightCellClaim()
            // The mirror group D₄ (2026-06-10): Π_Z = R·D (transpose first, ket reflection
            // by X^⊗N second); ⟨R, D⟩ ≅ D₄ of order 8, with the
            // windowed-converse spine V₄ {I, 𝓕, R, 𝓕R} as Klein subgroup; the palindrome
            // splits along the generators (D flips L_H, R carries −2Σγ); the polarity cube
            // axes are characters (bit_a/bit_b = Ad_{Z^⊗N}/Ad_{X^⊗N}, y_par = the transpose
            // θ, the antiautomorphism axis). Typed parents: KleinEightCellClaim (registered
            // immediately above), CommutatorDConjugationSign (F114) and
            // Pi2KleinV4DephaseSwapGroup (Welle 12's D), both registered earlier.
            .RegisterMirrorGroupD4Claim()
            // Three dephasing diagonals as one orbit (2026-06-14): {Q_X,Q_Y,Q_Z} is one orbit of the
            // single-qubit letter moves <h_zx,h_yz> (order 24; the genuine letter-S3 is <h_zx,t_yz>);
            // the three readings are the mirror D4 within a diagonal. The two three-folds do NOT form
            // S3 |x| D4: the letter moves do not normalize D4. Its TWO typed parents are the physics edge
            // welding the mirror-group and absorption clusters (previously joined only at d^2-2d=0):
            // MirrorGroupD4Claim (directly above) + AbsorptionTheoremClaim (registered ~line 174). Anchor
            // simulations/one_diagonal_mirror_group.py (the physics-first gate that corrected the first
            // hypothesis: the Y-transpose, and the permuter is the basis change <h_zx,h_yz>, not <R,D,h>).
            .RegisterThreeDephasingDiagonalsOrbitClaim()
            // YParity-axis seed (F102): standalone Tier1Derived Claim filling the cubic
            // Z₂³ architecture's YParity slot. Must come AFTER every Pi²-Inheritance Claim
            // above but BEFORE RegisterPolarityCubeMap so the cube map's b.Get<...>()
            // dependency resolves.
            .RegisterYParityIndependenceAtK3()
            // YParity-axis F103: Z₂³ refinement of F87 trichotomy at N=4 k=3.
            // First concrete derived class of F87Z2CubedRefinementBase; PolarityCubeMap's
            // YParityClaims grows from 1 to 2.
            .RegisterF87Z2CubedRefinementN4K3()
            // YParity-axis F105: Z₂³ refinement of F87 trichotomy at N=5 k=3.
            // Second concrete derived class of F87Z2CubedRefinementBase; PolarityCubeMap's
            // YParityClaims grows from 2 to 3. Frozen counts captured via SLOW_F105_BATCH
            // tool run; they match F103's bit-exactly (N-stability).
            .RegisterF87Z2CubedRefinementN5K3()
            // YParity-axis F106: Z₂³ refinement of F87 trichotomy at N=4 k=4.
            // Third concrete derived class of F87Z2CubedRefinementBase; PolarityCubeMap's
            // YParityClaims grows from 3 to 4. Frozen counts captured via SLOW_F106_BATCH
            // tool run; tests k-stability where F105 confirmed N-stability.
            .RegisterF87Z2CubedRefinementN4K4()
            // YParity-axis F107: F87 truly classification forces y_par = 0 (closed-form,
            // all dephase letters). First DERIVED-not-EMPIRICAL Claim in the family;
            // the Z criterion from Π_Z = R·D, carried to X and Y by the exact transports
            // between the canonical mirrors. PolarityCubeMap's YParityClaims grows from 4 to 5.
            .RegisterTrulyYParityZeroPurity()
            // YParity-axis F109: mother sector Klein (0,0) y_par-homogeneous soft pairs are y_par=1 pure across
            // all dephase letters. Sister to F107; together pin truly + mother-soft
            // y_par signature. Its non-truly half is soft by the colouring (F158).
            // PolarityCubeMap's YParityClaims grows from 5 to 6.
            .RegisterMotherSoftYParityOnePurity()
            // YParity-axis F110: F87-hard Klein-homogeneous pairs only in diagonal Klein cells with
            // Y-inversion. Aspect A by the colouring of the three non-diagonal Klein
            // cells (F158); Aspects B+C derived via the F103 §6 counting rule + §7 mechanism
            // + the closed windowed converse. Tier1Derived (promoted 2026-06-10, gate
            // WindowedConverseAllGammaClaim). PolarityCubeMap's
            // YParityClaims grows from 6 to 7.
            .RegisterHardCellYInversionPattern()
            // YParity-axis F111: Pure-D Template Rule sharpening F110 Aspect B at
            // k = N = 4 in the diagonal Klein cell. Per-pair structural criterion:
            // pair is F87-hard ⟺ at least one term is a pure-D template (uses only
            // dephase letter D and identity I). Implies F110 Aspect B 228:0 Y-
            // inversion as immediate corollary. Tier1Derived (promoted 2026-06-10 via
            // WindowedConverseAllGammaClaim, Pascal-Gram positivity; Mixed+Mixed = soft
            // closed via PROOF_F103 §7.4). PolarityCubeMap's YParityClaims
            // grows from 7 to 8.
            .RegisterHardCellPureDTemplate()
            // BitA-axis F108 Part 2: H of Π²_X-even bilinears + X-dephasing admits exact
            // operator-level palindrome (X-deph variant of Π_5bilinear). BitA twin
            // of F108 Part 1; must be registered BEFORE Part 1 (ctor parent).
            // PolarityCubeMap's BitAClaims grows from 1 (F61) to 2.
            .RegisterF108Part2Pi2XEvenAlwaysPalindromic()
            // BitB-axis F108 Part 1: H of Π²-even bilinears + Z-dephasing admits exact
            // operator-level palindrome (Π_5bilinear); together with F108 Part 2
            // (X-deph) + F108 Part 3 (Y-deph) covers all three dephase letters.
            // PolarityCubeMap's BitBClaims grows by 1.
            .RegisterF108Part1Pi2EvenAlwaysPalindromic()
            // BitB-axis F108 Part 3: H of Π²_Y-even bilinears + Y-dephasing admits exact
            // operator-level palindrome (Y-deph variant of Π_5bilinear). Y-deph
            // sibling of F108 Part 1 (same bilinear set, different dephase letter).
            // PolarityCubeMap's BitBClaims grows by 1.
            .RegisterF108Part3Pi2YEvenAlwaysPalindromic()
            // BitA-axis F112-X: cross-dephase sibling of F112-Z. Same Π-eigenvalue
            // balance identity with axis_d := bit_a substituted for bit_b: any H +
            // bit_a-homogeneous c_k under X-dephase Π_X polarity gives
            // ‖M_plus_half‖² = ‖M_minus_half‖² bit-exactly. Tier1Derived universal N
            // for both Hermitian and non-Hermitian H via Welle 13 (Route 1 direct
            // axis re-run + Route 2 Hadamard transport from F112-Z via Q_zx). Typed
            // ctor parent: F108 Part 2 (shared bit_a + X-dephase foundation). Welle 15
            // (2026-05-27) wired F112-X as the typed BitA twin of F112-Z, so F112-X
            // MUST be registered BEFORE F112-Z (the F112-Z ctor takes F112-X as the
            // BitATwinClaim parameter). PolarityCubeMap's BitAClaims grows by 1.
            .RegisterLindbladBitAPiBalance()
            // BitB-axis F112: Lindblad Π-eigenvalue balance under bit_b-homogeneous c.
            // Structural identity behind the polarity_coordinates_from_L diagnostic;
            // for any standard Lindblad system (Hermitian H + bit_b-homogeneous c_k)
            // the asymmetry ‖M_plus_half‖² − ‖M_minus_half‖² is exactly 0. Typed ctor
            // parents: F108 Part 1 (shared bit_b axis foundation via F38 / F63 Π²
            // eigenvalue formula on Pauli strings) + LindbladBitAPiBalance (typed BitA
            // twin, Welle 15). Sits on the BitB axis as the "polarity_coordinates
            // diagnostic identity" Claim. Tier1Derived universal N for both Hermitian
            // and non-Hermitian H. PolarityCubeMap's BitBClaims grows by 1; BitA-twin
            // status flipped from BitBSpecific (pre-Welle-15) to Filled.
            .RegisterLindbladBitBPiBalance()
            // BitB-axis F112-Y: Y-dephase sibling of F112-Z on the same bit_b axis
            // (Π_Y² and Π_Z² both grade by bit_b per F38). Same hypothesis on c
            // (bit_b-homogeneous), different polarity axis (Π_Y vs Π_Z). Tier1Derived
            // universal N: F112-Z read through Π_Y = Π_Z⁻¹ (F155), with Welle 13
            // Route 1 (axis-direct re-run with d = Y) and the quarter turn about X as
            // independent routes; D carries the F112-Z identity but keeps the letter. Typed
            // ctor parent: F108 Part 3 (shared bit_b + Y-dephase foundation).
            // PolarityCubeMap's BitBClaims grows by 1.
            .RegisterLindbladBitBPiYBalance()
            // BitB-axis F113: closed-form magnitude for the F112 polarity-asymmetry
            // counterexample. Sister to F112 on the same bit_b axis: F112 says
            // "in-scope → asymmetry = 0", F113 gives the exact magnitude
            // (4^N / 2) · Σ_l ω_l · (γ_pump,l − γ_T1,l) for the out-of-scope
            // Z-drive × amplitude-damping interference regime. Typed ctor parent:
            // F112 (LindbladBitBPiBalance). Tier1Derived at N=2, 3, 4 (bit-exact
            // via constructive parameter sweep); Tier1Derived general N (universal-
            // N algebraic derivation of the (1/2)·4^N coefficient in
            // PROOF_F113_COEFFICIENT_DERIVATION.md). BitBSpecific
            // BitATwin slot (intrinsically about Z-axis single-site drives, no
            // meaningful bit_a analog). PolarityCubeMap's BitBClaims grows by 1.
            .RegisterLindbladBitBPiBreakMagnitude()
            // F155 (2026-08-19): F113 generalised off the Z-diagonal. For H = A + iB with
            // both parts Hermitian, the PHYSICAL (no-jump) generator's asymmetry is
            // 4^(N+1)·Σ over bit_b-ODD strings of (−1)^#Z·a_σ·b_σ, bilinear and DIAGONAL in
            // the Pauli basis; F113 is its Z-diagonal special case (corollary 10). Same bit_b
            // axis, but the CoveredByHadamardDuality twin verdict rather than F113's
            // BitBSpecific: F155 assumes no channel, so the bit_a reading transports by the
            // global Hadamard. PolarityCubeMap's BitBClaims and its covered-by-Hadamard count
            // each grow by 1. Live witness: inspect --root f155.
            .RegisterPhysicalGeneratorPolarityBreak()
            // The antilinear triangle (2026-06-11): θ (transpose), conj (entrywise
            // conjugation), † (adjoint) close with id into one Klein four-group graded by
            // linearity ℓ and multiplicativity m; the transport law
            // μ∘L_H∘μ = ℓ(μ)·m(μ)·L_{μ(H)} is the one engine behind five existing proofs
            // (F114 θ-leg, the girth-ladder reversal kill, F112 Lemmas A+B †-leg, F113/F117
            // Hermitian conjugacy, the K_b mode mirror conj-leg); in the Pauli basis θ = D
            // and † = 𝒦, and ⟨R, D, 𝒦⟩ ≅ D₄ × Z₂ (order 16), the antilinear double of the
            // mirror group. NOT an IZ2AxisClaim (cross-axis structural, like
            // MirrorGroupD4Claim; cube-map counts unchanged). Typed parents:
            // MirrorGroupD4Claim, CommutatorDConjugationSign (F114), and
            // LindbladBitBPiBalance (F112), all registered above; the conj-leg claim
            // (ChiralMirrorTrajectoryClaim, Diagnostics) stays a prose edge.
            .RegisterAntilinearTriangleClaim()
            // F131, the mirror's order-sorting law (2026-07-16): mirror conjugation
            // reflects a parameter scan, M·G(x₀ + s·δ)·M⁻¹ = G(x₀ + σ_eff·s·δ) with
            // σ_eff = σ_op·χ_M, and a readout of definite mirror parity q reads only the
            // orders q·σ_eff allows: generic / EVEN / ODD / IDENTICALLY ZERO. Theorem A =
            // the unitary F71 site-reversal column (unconditional); Theorem B = the ζ²
            // anti-protection law (antiunitary Floquet Θ = T·K, tracking hypotheses).
            // NOT an IZ2AxisClaim (cross-axis structural, like AntilinearTriangleClaim).
            // Typed parents: ChiralKClaim (Theorem B's mirror), AntilinearTriangleClaim
            // (χ_M, the linear/antilinear character), and the F91 family
            // (F71AntiPalindromicGammaSpectralInvariance + F92/F93 twins, the owned
            // pair-sum invariance on the three scanned axes), all registered above.
            // MirrorWorld adoption: compute/MirrorWorld/OrderSorting.cs (sorting N).
            .RegisterMirrorOrderSortingClaim()
            // F132, the dead-set law (2026-07-16): the mirror-composition antiunitaries
            // V_g = (U_g·X^N)∘conj are exact symmetries of the XY+field Lindblad flow at
            // every fixed h; their kill sign is the N-free mod-4 function of the Majorana
            // degree; alive ⟺ (K_pop ∧ d ≡ 0 mod 4) ∨ (coherence ∧ K_coh ∧ d = N).
            // Necessity derived, sufficiency gated; the zz knob is the free-world fence.
            // NOT an IZ2AxisClaim (cross-axis structural). Typed parents: ChiralKClaim
            // (the sublattice gauge), AntilinearTriangleClaim (conj as the antilinear
            // leg), MirrorOrderSortingClaim (F131, the third-mirror sighting that opened
            // the doubly-mirrored zeros), all registered above. No MirrorWorld adoption
            // yet (second-consumer stance).
            .RegisterDeadSetLawClaim()
            // The F120 moment-tower pump channel (2026-06-11): amplitude damping is the
            // unique non-unital piece of the standard Lindbladian and pumps along pure
            // local Z (D[σ⁻_l](I) = +Z_l, D[σ⁺_l](I) = −Z_l), so the slope of ⟨H^j⟩ at
            // the maximally mixed state reads the girth-ladder tower t_j(l) = Tr(Z_l·H^j)
            // linearly: slope_j = (1/d)·Σ_l Δγ_l·t_j(l). Dephasing-blind, evolution-blind,
            // closed at detailed balance; rung 1 is F113 (asymmetry = −4^N·slope⟨H⟩
            // exactly); the curvature is exactly affine and fingerprints X/Y-flavored
            // parasites while Z-flavored ones stay invisible (complementary to F113's
            // Z-drive reader); the rung certificate is one-sided. NOT an IZ2AxisClaim
            // (cross-axis structural; cube-map counts unchanged). Typed parents:
            // LindbladBitBPiBreakMagnitude (F113, the bridge) and
            // F84ThermalAmplitudeDampingPi2Inheritance (the Δγ vacuum-rate pump weight),
            // both registered above; the Diagnostics girth-ladder primitive stays a
            // prose edge (compute primitive, not a Claim).
            .RegisterMomentTowerPumpChannelClaim()
            // The three-ladder hinge (Tier1Derived, 2026-06-15): girth(ℓ)/rung(k)/moment(j) are the two
            // factors of one F87-hardness coefficient on M = A + γQ, hinged by Q (spectrum = the rung,
            // action = the girth-moment projector). Parents AbsorptionTheoremClaim (the rung) +
            // MomentTowerPumpChannelClaim (the moments), both registered above. Live: inspect --root ladders.
            .RegisterThreeLadderHingeClaim()
            // Zero-Sector Immunity (Tier1Derived, PROOF_ZERO_IMMUNITY): the palindromic residual M
            // vanishes on the extreme weight blocks (w=0 {I,Z}^⊗N and w=N {X,Y}^⊗N) for every 2-body H
            // + Z-dephasing. Parents F1PalindromeIdentity + F61 + F63 + AbsorptionTheoremClaim, all
            // registered above. Live: inspect --root zeroimmune.
            .RegisterZeroSectorImmunityClaim()
            .RegisterCorrelatedZDephasingPriceClaim()   // the palindrome's price under correlated Z dephasing (THE_MIRROR_UNDER_A_SHARED_FIELD)
            .RegisterCooledBondPowerSumsClaim()   // cooled bonds: the seventh power sum reads the chain's ends, rings silent through the seventh (WHICH_BONDS_PAIR_UNDER_COOLING); live: inspect --root cooledbonds
            .RegisterThermalThirdMomentClaim()   // the third moment under cooling and heating, a field term and an arrow term, for every traceless H (F137); live: inspect --root thirdmoment
            .RegisterFluxAreaFifthMomentClaim()   // the fifth centred trace under cooling and heating: flux times the area of the rate triangle, summed over the triangles of the hopping graph (F137); live: inspect --root fifthmoment
            .RegisterTransportSeventhMomentClaim()   // the seventh centred trace under cooling and heating at second order in the rates: triangles, rings of five, rings of four through ZZ (PROOF_TRANSPORT_FORMULA_LOSS_AND_GAIN Theorem B, F137); live: inspect --root seventhmoment
            .RegisterSeventhMomentDegreeFourClaim()   // the seventh centred trace at fourth order in the rates: a sum over the triangles, the whole seventh trace closed (PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE and the pages beside it, Theorems 1, 2, 4 and 5, F137); live: inspect --root seventhfour
            .RegisterEqualTrianglePairingClaim()   // flux reversal on the equal triangle: paired only at one ratio or two equal rate points, else the fifth, seventh or ninth breaks (PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_PAIRING Theorem 3, F137); live: inspect --root equaltriangle
            .RegisterConditionedFieldPairingClaim()   // the conditioned field X₀(1 + Z₁) pairs exactly when s₀ = γ↓₁ at h ≠ 0, none of F137's carriers applying (F137); live: inspect --root conditionedfield
            .RegisterCatTurnedFieldSelfEncounterClaim()   // F168: the cat under a turned field, the first odd moment at 2N + 1 (THE_CAT_UNDER_A_TURNED_FIELD)
            .RegisterCatTwistedCouplingClaim()            // F168 under a twisted coupling: m_7 = 96·Σγ(div j)² (THE_CAT_UNDER_A_TURNED_FIELD)
            .RegisterTwoByTwoExceptionalPointClaim()   // the one closed 2 × 2 behind many exceptional points (THE_DOUBLE_ROOT); parent of QEpLaw, LEffMirrorAxis, CoherenceHorizon, TransitionBridge, Spin32, SodiumChainMirrorLadder, SeedHolonomy, ExceptionalCouplingSet; live: inspect --root twobytwo
            .RegisterQuditClockMirrorClaim()    // F172, the clock mirror (PROOF_QUDIT_CLOCK_MIRROR); parent F158, live: inspect --root clockmirror
            .RegisterSignedMaskBalanceClaim()   // F173, the signed balance of the flip masks (PROOF_SIGNED_MASK_BALANCE); parent the complement connection, live: inspect --root signedbalance
            .RegisterSpin32QuadrupolarMirrorsClaim()    // F167, the spin-3/2 nucleus and its two mirrors (THE_SODIUM_NUCLEUS_TWO_MIRRORS); parents F158 + the one closed 2 × 2, live: inspect --root sodium
            .RegisterSodiumChainMirrorLadderClaim()     // F167, the sodium chain's ladder of mirrors (THE_SODIUM_CHAIN); parents the nucleus + F158 + the one closed 2 × 2, live: inspect --root sodiumchain
            // Direct-sum decomposition (Tier1Derived, DIRECT_SUM_DECOMPOSITION): L = L_even ⊕ L_odd
            // by n_XY parity, equal halves 2^(2N−1), odd-N Π sector exchange with mirror-image
            // dynamics, superselection charge P_XY = Π²_X. Parents F1PalindromeIdentity + F61,
            // both registered above. Live: inspect --root directsum.
            .RegisterDirectSumDecompositionClaim()
            // Time-irreversibility exclusion (Tier1Derived, TIME_IRREVERSIBILITY_EXCLUSION): the typed
            // ARGUMENT behind F49's cross-term value — {L_H, L_Dc} vanishes only at N=2 (orthogonality),
            // the commutator does not (so NOT reversibility). Parent F49NonUniformCrossTermClaim
            // (registered above via RegisterF1Family). Live: inspect --root time-exclusion.
            .RegisterTimeIrreversibilityExclusionClaim()
            // Quarter-boundary uniqueness (Tier1Derived, UNIQUENESS_PROOF): the typed ARGUMENT behind
            // the ¼ value: in the coordinate CΨ, α=2 is the only order of R = C(Ψ+R)^α whose fold does not depend
            // on Ψ, and D=1−4CΨ has its single zero at ¼. Parent QuarterAsBilinearMaxvalClaim (Pi2 family, above).
            // Live: inspect --root quarter-uniqueness.
            .RegisterQuarterBoundaryUniquenessClaim()
            // Openness from the trace (Tier1Derived, INCOMPLETENESS_PROOF): a generator with non-negative
            // rates is closed iff trace(L) = 0, so a palindrome centred away from zero certifies an OPEN
            // system. The 5-candidate elimination that once read "therefore external" does not hold and the
            // noise ORIGIN is open. Parents PolynomialFoundationClaim + QubitDimensionalAnchorClaim (Pi2
            // family, above).
            // Live: inspect --root noise-origin.
            .RegisterNoiseOriginExclusionClaim()
            // Polarity cube map (cubic Z₂³ architecture inventory; aggregates every IZ2AxisClaim)
            // Must come AFTER every Pi²-Inheritance Claim registration above so its b.Get<T>()
            // dependencies resolve. Currently snapshot-only; rebuild registry to refresh.
            .RegisterPolarityCubeMap()
            // F157, the blind seat (Tier 1 derived, 2026-08-24; the span half proved 2026-08-25): with
            // the Z-dephasing on ONE seat j, the single-excitation blind count is
            // blind(j) = N - dim Krylov(e_j) = deg gcd(chi(H), chi(H struck at j)), an identity by Cramer
            // with no hypothesis beyond the real symmetry H_SE has, closing on the uniform open chain to
            // (gcd(2j+1, N) - 1)/2 with the ZZ term and gcd(j+1, N+1) - 1 without, and forced by PARITY
            // alone at every odd seat of every odd XY chain. The stationary manifold is the commutant of
            // the algebra generated by H and the seat projector; one cyclic vector forces that algebra to
            // End(K) + C[H|_W], so dim ker L_SE(j) = 1 + dim commutant(H|_W), which equals 1 + blind(j)
            // exactly when H restricted to the KRYLOV COMPLEMENT is simple. The Jacobi node lemma supplies that
            // on any zero-free chain in either book, so the zero bond is not the discriminator: [1,1,0,1,1]
            // breaks the identity and the zero-bond [1,0,1] holds. Parent: F4KernelDimensionByComponentsClaim
            // (registered above via RegisterF1Family), whose "which seat carries the gamma" question this
            // closes in the popcount-1 sector and leaves open above it.
            // Live: inspect --root blind (SeatCutBlindnessWitness, GF(p) Krylov ranks, a one-sided read of blindness, no eigensolver).
            .RegisterSeatCutBlindnessClaim()
            // The node-pair resolvent theorem (Tier 1 derived, 2026-09-12): on a zero-free real
            // symmetric open chain, nodes at both ends of a reduced-resolvent matrix element force
            // it to vanish. The general sufficient bond theorem says that a node at either
            // endpoint of a non-incident moved off-diagonal hopping preserves a blind mode while
            // the diagonal stays fixed and that bond remains
            // nonzero. With fixed diagonal, the two-arm continuant closes the same-baseline-energy
            // iff on any zero-free Jacobi path for r != 0,+1,-1. The uniform-centre family also
            // has total-count equality; off-centre arms can gain new blind energies.
            // Arbitrary-arm new-root classification, equality branch and straddling remain open. Parent:
            // F157, whose Jacobi node lemma supplies the premise. Gate: simulations/node_pair_resolvent.py.
            .RegisterNodePairResolventClaim()
            .RegisterMissingPhaseRelaxationScaleClaim()
            .RegisterMissingPhaseSlowReadoutClaim()
            .RegisterPalindromeTwoEndCountClaim()
            .RegisterOddHalfOfTheTraceClaim()   // F174 the odd half of the trace (PROOF_ODD_HALF_OF_THE_TRACE); live: inspect --root oddhalf
            .RegisterMirrorLocalityBoundClaim()   // the mirror's locality bound: Schmidt-rank(E) >= Schmidt-rank(rho_ss) via the Z corner Z^N (THE_CUBE_SITE_BY_SITE finding 1); parents F158 + F84 thermal channel; live: inspect --root locality
            // F116 golden/metallic router as a standalone Tier1Derived Claim (2026-06-22, the "C# witness
            // first" inverse gap: the live witness GoldenRouterWitness + the helper KBodyPalindromeRouting
            // already existed; only the tiered Claim wrapper was missing). An invertible period-4 per-site
            // product W = ⊗_l q_{l mod 4} ([a,a,b,b] on the golden locus, q²=−(2+φ)I) palindromizes the
            // Z-middle sliding-window ceiling: W L W⁻¹ = −L − 2σ on the open chain at every N≥3 for arbitrary site γ; the
            // ceiling cases are continuous-periodic-LOCAL, not non-local. Generalises to the metallic
            // family r(c)=(c+√(c²+4))/2 (polynomial identity in r); exclusion is deductive from K₁,K₂.
            // The c=0 "8 moduli" is held soft (finite-difference Jacobian, N=5 only). Two Tier1Derived
            // parents: F1PalindromeIdentity (the global palindrome W realizes locally for the ceiling
            // class, via RegisterF1Family at the top) + WindowedConverseThresholdClaim (the F87
            // two-reflection chiral spine its two-sided form instantiates, registered above; 5 ≥ 5 both).
            // Third parent: PalindromeTwoEndCountClaim (F158, Tier1Derived), which decides the weighted
            // template's soft set (PROOF §8, the soft set), so registered after it.
            // This router CLOSES PalindromeSoftCertifierClaim's k=3 ceiling (the certifier uses it as a
            // helper, so this is upstream of it: a see-cref, not a parent edge).
            .RegisterGoldenRouterClaim()
            // The complement connection (Tier 1 derived, 2026-09-30): with every site dephased, F158's far end
            // is the flat sections of d_y/d_x = H_xy/H_x̄ȳ on the hopping graph over bitstrings; Theorems 1, 3 and 5
            // are three classes where F138's converse holds exactly, at every N. Parent: F158.
            .RegisterPalindromeComplementConnectionClaim()
            // The one dephased seat (Tier 1 derived, 2026-10-01 to 2026-12-25): the jump on one seat alone, the
            // Heisenberg triangle's carriers and loci at N = 3, palindromes carried by neither a colouring nor a
            // site symmetry at N = 4, at N = 7 and, on two pairs beside the seat, at every N ≥ 5, and the dephased seat's
            // blindness, which under Heisenberg bonds with letter fields a palindrome without a colouring needs on up to four sites. Parents: F158, the complement connection
            // (the far equations written before Theorem 6's tree hypothesis) and F157's SeatCutBlindnessClaim (registered above).
            .RegisterOneDephasedSeatClaim()
            // F169, the colour law (Tier 1 derived, 2026-10-28): Heisenberg bonds, every site watched along an
            // integer axis; the palindrome holds exactly when a colour perpendicular to every axis carries every
            // field, proven on every connected graph. Parent: F158 (F165 adjacent, a second route).
            .RegisterHeisenbergColourLawClaim()
            // The cascade on the Ising chain (Tier 1 derived, 2026-12-22, experiments/mirror/THE_CASCADE_ON_THE_ISING_CHAIN.md):
            // with light along Y on the first site alone, F158's far element at every length, the spectrum as sums over an
            // even number of a hopping chain's modes; with every bond and transverse field on, Z fields before the last site
            // break it. Parent: F158.
            .RegisterIsingChainCascadeClaim()
            // F160, the cracked ring is exactly solvable (Tier 1 derived, 2026-09-02; the law derived and gated
            // 2026-08-31 in experiments/dynamics/THE_CRACKED_BELL.md): one bond of the XY ring detuned to u*J has
            // det(x I - H) = U_N(x/2) - u^2 U_{N-2}(x/2) - 2u, so the whole single-excitation spectrum is the
            // zero set of one curve G(k) on (0, pi); u is a boundary condition between the chain comb (u = 0,
            // F2b) and the ring comb (u = 1); the condition is the walk-time step's transmission amplitude with
            // one round trip of phase; the split's next order is c_m = 1/2 - 1/(N sin^2 k_m); the departures past
            // u = 1 are a parity law read off two linear factors, at most one per side by Weyl's inequality; and the
            // road's velocity at the chain end is F65's first-order coefficient comb a_k with alternating sign. Parents
            // TopologyBandEdgeClaim (the ring row and the Scope fence that is this curve's Perron root) and
            // F2bXyChainSpectrumPi2Inheritance (the u = 0 end). No Diagnostics witness: the from-below home is
            // MirrorWorld's Crack (compute/MirrorWorld/Crack.cs), which meets the identity over the integers.
            .RegisterCrackedRingExactCurveClaim()
            // F161, each computed order of a collision gap reads one comb under an integer multiplier (Tier 1
            // derived, 2026-09-02, docs/proofs/PROOF_COLLISION_GAP_ODD_ORDERS.md): expanding a chain level in the
            // cracked ring's wrap bond puts each of the five computed coefficients on a multiplier ladder, the even
            // orders on M_j with odd multipliers and the odd orders on X_2j = -M_{n+2j} with even ones; a collision is
            // a rational identity among roots of unity, so it survives every multiplier that merely permutes the comb,
            // which is a gcd. At odd n that empties the third order for EVERY collision pair; at even n the
            // doubled-label ROT3 shape carries the twelve non-mirror standing pairs instead; and either way the first
            // multiplier that fails is 3, the prime F129 needs for an odd-modulus collision to exist at all, so X_6
            // first enters at fifth order. The sharp criterion is per minimal PIECE and its ratio-order, under which
            // the 60 pairs with a vanishing second order are F129's family C. Parent CrackedRingExactCurveClaim
            // (F160, the polynomial that is the whole input); F129 by anchor only, its typed home being Tier1Candidate.
            // No Diagnostics witness: the claim itself recomputes in Z[zeta_2n] at call time, and the gate is
            // simulations/collision_gap_odd_orders.py.
            .RegisterCollisionGapOddOrdersClaim()
            // F162, the blind seat's sector factorisation (Tier 1 derived, 2026-09-03,
            // docs/proofs/PROOF_BLIND_SEAT_TWO_AXES.md section (i)): on the end-pair-anisotropic open chain the
            // congruence S_p*alpha_{N-1-p} = -S_n (mod alpha_p), the Chebyshev addition formula twice closed by
            // F160's Cassini identity, carries the two reflection sectors' halves-resultants onto F157's own locus
            // polynomial up to the single common factor Res(alpha_p, S_p) = (-1)^C(p,2). With every resultant taken
            // FOLD HALF FIRST the outer one is (-1)^C(p+1,2)*Q_E*Q_O, an exponent reading the fold coordinate
            // p = min(j, N-1-j) and NOT N, and each factor is an integer constant times one linear factor per
            // NON-POLE root of its sector comb, a pole contributing a constant instead. That closes both constants
            // sections (g) and (h) left open, and they turn out to be one object. Parents SeatCutBlindnessClaim
            // (F157, the locus it factorises, which states no sign and no leading coefficient) and
            // CrackedRingExactCurveClaim (F160, the Cassini step). No Diagnostics witness: the claim itself
            // recomputes in Z[t] at call time on a road the gate does not take, Euclidean resultants instead of
            // Sylvester determinants, one integer knob at a time instead of symbolically, and the sector parity as
            // an exact remainder instead of readings in the node field; the gate is
            // simulations/blind_seat_two_axes_proof.py block W.
            .RegisterBlindSeatSectorFactorisationClaim()
            // F163: N=6 complex-q A2 semisimplicity and local end-bond unfolding.
            // Parents supply F131 order sorting and F89d partner-block transport only.
            .RegisterRouteBN6A2UnfoldingClaim()
            // F164, the N=5 real-q A2 locus (Tier 1 derived, docs/proofs/PROOF_N5_REAL_Q_DIABOLIC.md): the only
            // Route-B point at N=5 or N=6 whose parameter q and resulting spectral eigenvalue lambda are both real carries a
            // SEMISIMPLE double eigenvalue, by a field argument rather than a contour reading. A2_O irreducible of degree 13 puts the
            // physical t0 in one Galois orbit with the twelve real t where the block is real symmetric, and rank is
            // preserved by every embedding, so the Hermitian-axis verdict transfers across the complete 26-member
            // R-odd orbit. Current N=5 status: 38 distinct exact-certified semisimple loci and 20 nonreal-q R-even
            // numerical-only loci; the classifier independently reads all 32 nonreal-q loci;
            // an empty exactRankCertificates array is classifier-local provenance. At N=6, exact rational tBox.real
            // intervals exclude zero for all 266 loci. No typed parents or ancestors. Live witness
            // RouteBN5RealQSemisimpleWitness, inspect --root n5diabolic, pins the coupling book by spectrum, reads
            // real symmetry against 0.0, and gates the N=6 exclusion from the rational intervals rather than midpoints.
            .RegisterRouteBN5RealQSemisimpleClaim()
            // The certified local remainder at the N=6 crossing N6-E-A2-T-007 (Tier 1 derived,
            // docs/proofs/PROOF_ROUTE_B_N6_REMAINDER_BOUND.md): F163 proves the crossing semisimple and states
            // that the algebraic corollary supplies no remainder bound and no explicit epsilon radius. A 512-bit
            // complex-ball Banach contraction closes exactly that, for this one crossing: both EP2 branches are
            // holomorphic on certified eta disks 2^-20 / 2^-18 / 2^-20 for the one/even/odd end profiles, the odd
            // profile being analytic in eta = epsilon^2 so that its disk reads |epsilon| <= 2^-10, and the corrected
            // Taylor tail is bounded relative to the actual displacement q(eta)-q0. Sufficient neighborhoods, not
            // maximal ones; no radius uniform over the 266-locus family. Single typed parent F163, whose exact
            // rank, semisimplicity, factorization and unique-repeated-root results are explicit premises here.
            .RegisterRouteBN6RemainderBoundClaim()
            // Open questions
            .RegisterF1OpenQuestions()
            .RegisterF86OpenQuestions()
            .Build();
    }
}
