# MirrorWorld

*World of Mirrors (the name reversed: WoW, the Object Manager genre). Built 2026-06-28.*

The spiral reversed. We had an over-grown structure; here we went the other way, down to
the atom, and from the base up rebuilt the framework's core Tier-1 structure in a clean,
sober ontology. Its initial closed-form base adopts tier-labelled results from the repo
(`docs/ANALYTICAL_FORMULAS.md`, the proofs in `docs/proofs/`, the typed Claims), including
measured Tier-2 entries. Later objects also carry constructions first worked out here.
MirrorWorld gives those results and constructions a common shape.

It started as a static reader of closed forms. Later the same day it grew a **running engine**
(the diagonal protocol, below) that made the world *move* -- and, with the cuts that moving
forced us to find, **broke our complexity wall**: a state's dynamics at N=60-100, where the
eigendecomposition died at N=8.

Standalone .NET 10.0, no `RCPsiSquared.*` references. `MirrorWorld.Tests` pins the adopted
numbers and dynamics steps in the cases and regimes named by its tests.

**Start here.** `dotnet run --project compute/MirrorWorld -- help` lists every run mode with one line.
Instruments with a short page of their own: [the sextant](instruments/SEXTANT.md), which answers whether the
spectrum of a setting you give it pairs and names the reader that decided; [the
theodolite](instruments/THEODOLITE.md), which reads mirrors and copies of a few restricted forms as equations
in their entries; [the end count](instruments/ENDCOUNT.md), which answers the sextant's question, within
the limits on its page, for settings whose every jump is a Pauli string at a positive rate by counting the
spectrum's two ends, exact where one of its exact readings applies; [the sieve](instruments/SIEVE.md), which
asks that question of a cell laid on chains and rings, at each length up to ten sites and, as far as its readers
reach, at every length; and [the letter cube](instruments/LETTERCUBE.md), in whose letters the sextant and the
theodolite read, which gives a Pauli string its point under the three lights and the rate each light charges it,
and reads the steps a term of H makes and the arrows of a jump on one site.

*Vocabulary, once.* MirrorWorld is part of the **R=CΨ²** project (mirror symmetry in open quantum
spin chains; repo root). The basic parameters: **N** = the number of two-level units (the chain
length); **J** = the bond coupling; **γ** = the dephasing rate (the "watching"); **Q = J/γ** (the
regime knob). **Tier1Derived** has an analytic proof; **Tier1Candidate** has a strong numerical witness
without a full derivation; **Tier2Empirical** is an observed pattern and **Tier2Verified** a
hardware-confirmed prediction; open questions are labelled separately. **The
spiral** = the over-grown main framework this sober base deliberately reversed away from. The
**F-numbers** (F63, F65, …) are the project's catalogued results with tier labels (closed forms here, structural proofs in `docs/proofs/` where available), indexed in `docs/ANALYTICAL_FORMULAS.md`;
other inherited terms (Klein cells, Grading B, the Born split, Q\*(N) the coherence horizon) live in
`docs/GLOSSARY.md`.

## The ontology (two buckets, nothing interpreted)

Every output of an object is exactly one of two things:
- **Own** (left): the object produces it itself.
- **Inherited** (right): it comes from the parent, walked up the chain.

That binary, nothing more. `World` is the root (inference-free, `Own` = the frame x/y/z);
all "inherited" ultimately comes from here, with one exception since 2026-09-01: `Cyclotomy` is
a second parentless root (its parent deliberately open since 2026-08-03, a predicate over a
range being no object's output), and `Crack` hangs on it, so `Crack`'s inherited bucket carries
the two combs and no frame. `GameObject` is the base (`Own` abstract,
`Inherited` walks up the parent chain). The missing jump: an object does not own its
x/y/z; that is the inheritance edge System → Object.

## What is here

One line per object. Where an object's account is longer than a line, it sits on its group's page in [objects/](objects/), linked in the last column; every object also has the head comment of its `.cs` file. How to use an instrument: [instruments/](instruments/). The from-below tests, class by class: [MirrorWorld.Tests](../MirrorWorld.Tests/README.md). `help` prints every run mode with one line.

### The base ([objects/BASE.md](objects/BASE.md))

| File | What | Run mode | In full |
|------|------|----------|---------|
| `World.cs`, `GameObject.cs` | the root + the own-vs-inherited base |  |  |
| `Pair.cs` | a bare coherence \|i⟩⟨j\|, disagreement k = popcount(i⊕j), rate −2γk (empty world: dephasing only) |  |  |
| `PauliMode.cs` | the symmetry-adapted superposition (a Pauli string of XY-weight k), four Klein cells; `Enumerate` the shared 4^N basis |  |  |
| `Pixel.cs` | **the pixel**: which one-seat pages (2×2 matrices) give each of three lights, along X, Y and Z, a clear answer, the light taking all of the page or nothing; every possible answer is asked for and four are given, by X, Y and Z, the axes that were put in, and by I, which was not; as glass between a red, a green and a blue lamp they are red, green, blue and white | `pixel` |  |
| `Block.cs` | Grading B, the (N+1)² joint-popcount blocks C(N,p)·C(N,q) |  |  |
| `PauliString.cs` | the world's **exact string algebra**: a Pauli string as two bit masks (up to 32 sites), the product with its phase i^k and the commutation test, both read off popcounts. Machinery like `ModP`, not a GameObject; judged against dense matrices built letter by letter. |  |  |
| `ModP.cs` | the world's **exact arithmetic**, in one place |  | [BASE.md](objects/BASE.md#modp) |
| `SparseTable.cs` | the **elimination** the end count runs on: a sparse integer matrix laid out once, its rank and the relations among its rows modulo as many primes as asked, in machine words of its own. Machinery like `ModP`, not a GameObject |  | [BASE.md](objects/BASE.md#sparsetable) |
| `Binomials.cs` | the theodolite's **binomial machinery**, like `ModP` no GameObject: equations ∏ u^e = Num/Den kept as equations and never as numbers |  | [BASE.md](objects/BASE.md#binomials) |
| `Topology.cs` | the geometry: chain / ring / star / complete bond generators |  |  |
| `Formulas.cs` | the adopted F-registry closed forms, each verbatim and tier-tagged | (default) | [BASE.md](objects/BASE.md#formulas) |
| `Program.cs` | the full sober run (default) + the run modes (see Run); R-parity and mod-4 inline | (default), `help` |  |
| `RunModes.cs` | every run mode with its one line, the list `help` prints | `help` |  |

### The mirrors and the closed forms beside them ([objects/MIRRORS.md](objects/MIRRORS.md))

| File | What | Run mode | In full |
|------|------|----------|---------|
| `Mirror.cs` | **the first mirror in the world of mirrors**: the block-lattice group of eight, every leg an entry-wise rearrangement at the same coupling; the folds pay λ → −λ − 2Nγ | `mirror` | [MIRRORS.md](objects/MIRRORS.md#mirror) |
| `MirrorGroup.cs` | **the mirror group** (F118): Π_Z = R·D, the dihedral D₄ of signed permutations | `group` | [MIRRORS.md](objects/MIRRORS.md#mirrorgroup) |
| `AntilinearTriangle.cs` | **the antilinear triangle** (F119): θ / conj / † as one Klein four-group, docking onto the mirror group as the double D₄ × Z₂ | `group` | [MIRRORS.md](objects/MIRRORS.md#antilineartriangle) |
| `ParameterKlein.cs` | **the parameter-side Klein V₄** (F91 + F92 + F93): the V₄ on each parameter axis, shared diagonal blocks | `klein` | [MIRRORS.md](objects/MIRRORS.md#parameterklein) |
| `OrderSorting.cs` | **the mirror's order-sorting law** (F131 Theorem A) | `sorting` | [MIRRORS.md](objects/MIRRORS.md#ordersorting) |
| `GammaFold.cs` | **the pair of mirrors on the gamma axis**: L_anti(γ) = L(−γ) − 2σ·Id, the price veil | `gammafold` | [MIRRORS.md](objects/MIRRORS.md#gammafold) |
| `Router.cs` | **the golden ceiling router** (F116), the metallic family on the soft line | `router` | [MIRRORS.md](objects/MIRRORS.md#router) |
| `Hardness.cs` | **the hardness of the palindrome**: the F87 bloc without a spectrum | `hardness` | [MIRRORS.md](objects/MIRRORS.md#hardness) |
| `Seed.cs` | **the within-block endpoint-nullity surplus** beside the self-dual seed (F89), held as a COUNT, no eigensolver | `seed` | [MIRRORS.md](objects/MIRRORS.md#seed) |
| `LevelCollision.cs` | **the level-collision law** (F129): the six-cosine sibling of Seed's three-cosine world | `collision` | [MIRRORS.md](objects/MIRRORS.md#levelcollision) |
| `Cyclotomy.cs` | **the lattice our angles are forced onto**: the turn fractions of path and ring | `cyclotomy` | [MIRRORS.md](objects/MIRRORS.md#cyclotomy) |
| `CollisionGap.cs` | **the collision gap** (F161): what two levels that AGREE do once the road starts to move under them | `gap` | [MIRRORS.md](objects/MIRRORS.md#collisiongap) |
| `Divisor.cs` | **the frozen divisor** (F140): a VALUE the Hamiltonian cannot move | `divisor` | [MIRRORS.md](objects/MIRRORS.md#divisor) |
| `Atmosphere.cs` | **the atmosphere**: the Mirror's price when the sites' Z watchings co-vary | `atmosphere`, `atmosphere gallery` | [MIRRORS.md](objects/MIRRORS.md#atmosphere) |
| `BlindSeat.cs` | **the blind seat** (F157): what one watched seat cannot touch, past the wall to N = 200 | `blind` | [MIRRORS.md](objects/MIRRORS.md#blindseat) |
| `GreyRoom.cs` | **the grey room** (F171): each block's room against the ladders' C(N, k) | `greyroom` | [MIRRORS.md](objects/MIRRORS.md#greyroom) |
| `NeuralPalindrome.cs` | F36/F37's **conditional matrix identity** QJQ + J + 2sI = 0 for an involutive permutation Q | `neural` | [MIRRORS.md](objects/MIRRORS.md#neuralpalindrome) |
| `FlavorSplit.cs` | the flavor split of the flavor-resolved T₂ experiment's neural reading as F36's pairing in closed form | `neural` | [MIRRORS.md](objects/MIRRORS.md#flavorsplit) |

### The access layer ([objects/ACCESS.md](objects/ACCESS.md))

| File | What | Run mode | In full |
|------|------|----------|---------|
| `Marginal.cs` | **the local page**: the reduced state of a chosen site-set, the partial trace as an atom |  | [ACCESS.md](objects/ACCESS.md#marginal) |
| `DoubleSlit.cs` | **the double slit, composed**: `Field` at N=1 | `doubleslit` | [ACCESS.md](objects/ACCESS.md#doubleslit) |
| `Cat.cs` | **Schrodinger's cat, composed**: `Field` at N | `cat` | [ACCESS.md](objects/ACCESS.md#cat) |
| `SpookyAction.cs` | **spooky action, composed**: the k=2 middle of the triptych | `spooky` | [ACCESS.md](objects/ACCESS.md#spookyaction) |
| `Witness.cs` | **the witness reading** (F135 + F136): who records and WHAT, read off pair pages in closed form | `witness` | [ACCESS.md](objects/ACCESS.md#witness) |

### The running engine and the dynamics readings ([objects/RUNNING.md](objects/RUNNING.md))

| File | What | Run mode | In full |
|------|------|----------|---------|
| `Field.cs` | **the empty world, running**: weights on pairs, one `Step` is the disagreement-decay; structure (diagonal) stays, novelty (off-diagonal) fades | `grow` |  |
| `Restless.cs` | **the living world**: the full Lindblad loop ρ̇=−i[H,ρ]+D[ρ] (RK4); the handshake H births novelty FROM structure | `live` |  |
| `Cone.cs` | **the memory cut**: a single excitation as an N×N block (not 4^N) -- the dynamics at large N; since 2026-08-24 the light can sit on chosen seats (an optional per-site profile, Restless's parameter; Renewal's premise stays the uniform scalar) | `cone`, `spread` |  |
| `Lattice.cs` | **the bridged lattice of worlds**: the Klein V₄ of watchings run as four `Restless` worlds | `lattice` | [RUNNING.md](objects/RUNNING.md#lattice) |
| `Redistribution.cs`, `Clock.cs`, `Survivor.cs` | the static dynamics readings | (default); `regime` for `Clock` | [RUNNING.md](objects/RUNNING.md#redistribution-clock-survivor) |
| `WalkTime.cs` | **the walk-time step reading**: the coupling-defect walk-time step, and read backwards the front letters and the decoder | `walk`, `walk decode` | [RUNNING.md](objects/RUNNING.md#walktime) |
| `Warble.cs` | **the warble**: the cracked ring, every m ↔ N−m pair split by the same 4δJ/N to first order in δ | `warble` | [RUNNING.md](objects/RUNNING.md#warble) |
| `Crack.cs` | **the crack** (F160): the ring's cracked wrap bond, solved | `crack` | [RUNNING.md](objects/RUNNING.md#crack) |
| `Renewal.cs` | **the renewal cut** (F126): the watched single-excitation populations from clean propagation plus the Volterra refill ladder |  | [RUNNING.md](objects/RUNNING.md#renewal) |

### The instruments ([objects/INSTRUMENTS.md](objects/INSTRUMENTS.md))

| File | What | Run mode | In full |
|------|------|----------|---------|
| `EndCount.cs` | **the end count** (F158): the palindrome as a count of the spectrum's two ends | `endcount`, `endcount read`, `endcount sweep`, `endcount f138` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#endcount), [how to use](instruments/ENDCOUNT.md) |
| `Carrier.cs` | **the carrier**: the far element W of a row that pairs through one | `carrier` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#carrier) |
| `LetterCube.cs` | **the letter cube**: points, heights, steps, arrows, moves | `lettercube` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#lettercube), [how to use](instruments/LETTERCUBE.md) |
| `Sextant.cs` | **the sextant**: does the spectrum pair, by which reader; its sectors | `sextant`, `sextant decide`, `sextant tilted` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#sextant), [how to use](instruments/SEXTANT.md) |
| `TiltedAxes.cs` | F138 off the letters, the draws and the cube's rule the sextant reads them against, and the colour law by which the sextant decides under Heisenberg bonds with every site watched on a connected graph (F169); machinery, not a GameObject | `sextant tilted`, `sextant decide` |  |
| `SandwichSum.cs` | **the sandwich sum**: a sum of sandwiches ρ ↦ Σ_t w_t·A_t ρ^(T) B_t, held exactly on the letters | `sextant` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#sandwichsum) |
| `Theodolite.cs` | **the theodolite**: site-local mirrors as binomial systems, every N on chains and rings | `theodolite`, `theodolite read` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#theodolite), [how to use](instruments/THEODOLITE.md) |
| `Sieve.cs` | **the sieve**: a family of cells, fast no and every-N readers first, end count last | `sieve`, `sieve cells` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#sieve), [how to use](instruments/SIEVE.md) |
| `Stitch.cs` | **the stitch**: under Z dephasing on every site, the far elements X^⊗N·D whose diagonal is a product of one-site and two-site phases | `sieve` | [INSTRUMENTS.md](objects/INSTRUMENTS.md#stitch), [how to use](instruments/SIEVE.md) |

### The tests

`../MirrorWorld.Tests/*.cs`: 1365 from-below tests, listed in [MirrorWorld.Tests/README.md](../MirrorWorld.Tests/README.md).

## The closed-form base (the stopping line 2026-06-28; coverage closed 2026-07-04)

**The 2026-06-28 computable list is fully collected.** Every F-registry entry the stopping line
counted as a "number or formula per N replacing a matrix computation" is in `Formulas.cs`: the
core out of F1-F71 (38 of the 71, NOT contiguous, the other 33 ids being registry entries the
stopping line did not count as computable), the k-body residual trichotomy F85, the Mandelbrot cardioid F97,
plus the tail F98 (Dicke asymptote), F121 (qudit palindrome), F122 (structural ceiling),
F124 (band-edge invariant, whose end-weight E is exactly the k=1 rung of the already-adopted
F65 ladder), and the D-relations D1/D4/D6. The last three remnants (F85, F97, F124), reserved
2026-06-28 as the clean stopping point, were collected 2026-07-04.

**And the stopping line undersold the middle range.** A 2026-07-04 delta survey (the full registry
against the adopted set) found the F72-F120 range holds more genuine closed forms than "mostly
structural" suggested. The first two came home the same day: F75 (mirror-pair mutual information,
2h(p) − h(2p), the Bell ceiling at p = 1/2) and F76 (its pure-dephasing envelope, λ = e^(−4γ₀t);
the 0.93 is the γ₀ signature, not a constant). The adoption's from-below pin immediately paid for
itself: three stale cells in the registry's own F76 table (the N = 9/11/13 pure-dephasing column)
were caught against a rerun of the cited `envelope_study.py` and corrected at the source.
The next three followed the same day: F95 (the θ-compass at the quadratic discriminant zero,
whose Lindblad face c = γ² + J², b = γ gives θ = arctan Q, the adopted Clock's one-mode angle (the Clock without N) wherever both
are defined, J ≥ 0 and γ > 0; every compass point (c, b) with c ≥ b² is the Clock at γ = b, J = √(c − b²), so what
the compass adds is a reading rather than a domain: at b = ½ it reads c as CΨ, which is F15; the Clock
reaches past the compass to γ = 0 and J < 0), F99
(the five canonical trig angles giving the Pi2 dyadic ladder {0, ⅛, ¼, ⅜, ½}, the silver-ratio
Dicke weight at 45°), and F88b (the popcount-coherence Π²-odd/memory closed form, whose adjacent
K-intermediate anchor IS the adopted F98). The F87-hardness bloc followed as one piece (`Hardness.cs`, below): the survey's warning
"adoptable only as a bloc" turned out to be exactly right and exactly manageable, because the
bloc had already rebuilt itself eigensolver-free -- MirrorWorld adopts the certificates
(valuation, parity, traces), never the spectral classifier they replaced.

**Still outside F72-F120** (updated 2026-07-04 after the review pass; the earlier "F100-F120
follow-ons stay out" wording predated the Hardness/Router/MirrorGroup adoptions and was stale):
the residual M operator identities (F78-F84) and the F108 palindrome family, F87's spectral
DEFINITION itself (with the F104 engine -- what the Hardness certificates replaced), the
F112-F114 balance/conjugation laws, F120's hardware protocol, and the boundary-excluded paths
(F86 EPs, F89/F90 braid + monodromy -- but F89's endpoint-nullity surplus came home 2026-07-07 as `Seed.cs`; only the locus q*,
the shadow, and the holonomy stay out). Also still open from the delta survey's adoptable bucket:
and F100/F101 -- re-examined 2026-07-12 and OUT after all: their Tier-1 content is the exact
oddness of the c₁ bond-mirror deviation, but c₁ itself is read by a numerical fit, so there
is no closed form to adopt without the fit apparatus; the
operator-side twins F91/F92 are already home in `ParameterKlein.cs`. The closed-form singles
bucket is now EMPTY (F74 + F77 adopted 2026-07-12; F73 adopted 2026-07-12 as F74's n = 0
mono-chromatic end, Restless-pinned; F72 adopted 2026-07-12, the DD + CC site-purity split,
all-sector-pinned; F94 + F96 adopted together 2026-07-12 as the Born-deviation table,
setup-specific scalars, sym3/sym5 recomputed exactly);
"the delta list is done" below means the survey's SHORTLIST, not its whole bucket.

**One deliberate exception (2026-07-03): `Mirror.cs`, the first OPERATOR adoption.** An inventory
pass (turning this world around and looking at what is missing) found that the world of mirrors
held only mirror *signatures* (the Π² parity signs, the Klein cells) and not a single mirror as an
object -- and nothing non-normal anywhere: no Jordan, no defective, no braid. The fold-lattice
lemma (PROOF_CODIM1_BY_ADDITIVITY §7) is the one structural piece that fits this world's own
genre, because it is not an eigen-story but an exact REARRANGEMENT: checkable cell by cell,
machine zero, no eigensolver. So the mirror came home. The boundary it draws is now principled
instead of accidental: **states and their mirrors live here; the paths (the braid, the monodromy,
the EP's shadow and its i^4 holonomy) stay in the main repo** -- they are properties of ways, not of
objects, and a catalog cannot hold a way, only what the way leaves behind. **Refined 2026-07-07
(`Seed.cs`):** the endpoint-nullity surplus associated with the seed problem, held with ranks only and no
eigensolver, is the way's LEAF, not the way, so it lives here; the finite-q locus and Jordan character,
the shadow (the projector norm), and the i^4 holonomy stay out. The line is genre, not topic: adopt the
proven count (F89's nullity surplus), never the census scan that located it -- the same move Hardness.cs
made with the F87 certificates.

**The exception's closure (2026-07-04): `MirrorGroup.cs` + `AntilinearTriangle.cs` (F118 + F119).**
`Mirror.cs` had been operating with a group of eight it did not own as an object. F118 is that
group at the operator level -- the palindromizer factors as Π_Z = R·D, ⟨R, D⟩ ≅ D₄, eight signed
permutations of the Pauli basis -- and it passes the same genre test that let the Mirror in: not
an eigen-story but exact rearrangements, phases in {±1, ±i}, compared with no tolerance at all.
F119 (the antilinear triangle θ / conj / †, with the transport law as its engine) docks on as the
antilinear double D₄ × Z₂. The R row of the palindrome split carries the same constant the fold
legs pay as the price: the two objects are one mirror read at two altitudes, block lattice below,
operator algebra above. Still outside: the other uniform palindromizers (P4 among them, which lies in LetterCube's
one-site closure; the proof's §5 describes them), and the letter group S₃. F118 named it open as the completion
S₃ ⋉ D₄; that shape was disproved in the proof's §5, because the letter moves do not normalize D₄
(the coherence-space closure has order 768/gcd(N,4), never 48), so what stays outside is the letter S₃
itself, not a product waiting to be built. The letter moves themselves are LetterCube's candidate
moves: its one-site closure of 192 maps modulo a global phase holds them beside R and D, and the Sextant
asks each of a setting; this group stays D₄.

**The third structural adoption (2026-07-04): `ParameterKlein.cs` (F91 + F92 + F93).** The same
genre test again: the proofs' sharper conclusion is entry-wise (the F71-refined diagonal-block
matrix elements depend only on the parameter pair-sums), so the spectral-invariance statement the
registry carries is verified here WITHOUT an eigensolver -- two profiles in the anti-palindromic
orbit produce identical diagonal blocks, cell for cell, on every (p,q); the cross-blocks carry the
whole breaking, and through them L's own rates move. One object, three axes: γ (F91), J (F92),
h (F93); run mode `klein N`.

## The running engine (the diagonal protocol)

The protocol here lifts the R=CΨ² running rules out of the physics as "a world that grows itself".
MirrorWorld builds it from the atom up, sober. Three
objects, each a `GameObject` (the two buckets kept):

1. Give each ordered basis pair `|i⟩⟨j|` a weight.
2. Ask how many sites disagree: `k = popcount(i XOR j)`.
3. With `H = 0`, watch at rate `−2γk`; the diagonal (`k = 0`) stays and off-diagonal novelty fades.
4. With an excitation-conserving `H`, evolve `−i[H,ρ] + D[ρ]`; motion also creates coherence from populations.

- **`Field`** -- the empty world, *running*. A weight on every pair; one `Step` applies the one
  question (how much do two possibilities disagree?): each weight fades by its `Pair` rate −2γk.
  The diagonal (k=0) stays = structure; the off-diagonal fades = novelty. The Born split, in time.
- **`Restless`** -- the living world. The full Lindblad loop ρ̇ = −i[H,ρ] + D[ρ], RK4-stepped.
  The handshake H (a flip-flop on the bonds) makes coherence out of population -- novelty BORN
  from structure -- while the watching culls it. "Fades" becomes "lives".
- **`Cone`** -- the memory cut. For a single excitation the block is the N sites, so ρ is N×N
  (not 2^N×2^N): the same dynamics `Restless` runs in its (1,1) block (pinned to agree to 9
  decimals), in O(N²) memory. This is what reaches large N.

**The knower's cuts** (the "two systems": the static closed forms cut the running loop's clock
cycles -- we never compute what we already KNOW with certainty): **(a)** the immortal diagonal
(k=0, rate 0, never stepped); **(b)** the Hermitian mirror ρ=ρ† (store one triangle, derive the
other); **(c)** the joint-popcount block (F63: H conserves the excitation number, so cross-block
cells are forbidden, 0 forever); the **memory cut** (`Cone` stores only the block); and the
**renewal cut** (`Renewal`, F126, adopted 2026-07-13): the walk in the light is the clean wave
repeatedly caught and released, so the populations in the light are computable from purely CLEAN
propagation plus bookkeeping, the dissipator never stepped, only accounted. Which
cuts are valid depends on the world's laws: turning H on invalidates (a) but unlocks (c). The
block cut (c) is topology-invariant (any excitation-conserving handshake shares the F63 blocks);
F126's renewal identity is topology-blind; this Renewal implementation uses a chain-specific clean kernel.

**The broken wall.** The eigendecomposition died at 4^N (N=8, ~73 GB) because it is *global*
(all blocks, with a largest half-filling block C(N,N/2)² ~ (2/π)·4^N/N for even N). A state's *dynamics* is
block-local: a single excitation is N², polynomial. `Cone` runs it at N=60-100 (`-- cone` is the
ballistic light-cone; `-- spread` validates the ballistic→diffusive crossover L~Q/2 against known
transport physics). The first time we compute past our own complexity wall -- a break in *reach
and method*, not in physics (the crossover is textbook; F65 and the asymptotic Q* slope are
proven, while finite Q* readings are tabulated, so re-checking them is validation). Our own Compute (eigendecomp, N=8) vs Propagate (dynamics, N=15)
already lived this split; the block-local cut just NAMES why.

## Run

```bash
dotnet run --project compute/MirrorWorld -- help          # every run mode with one line (RunModes; RunModesTests holds the list against the dispatch in Program.cs)
dotnet run --project compute/MirrorWorld                  # the full sober run (the closed-form base)
dotnet run --project compute/MirrorWorld -- neural        # F36/F37: conditional matrix identity, constructed examples, entrywise residuals; FlavorSplit's C₄ ring blocks and ratio
dotnet run --project compute/MirrorWorld -- grow          # Field: the empty world splits (rules 1-3)
dotnet run --project compute/MirrorWorld -- live 4 chain  # Restless: the living world (novelty born); args: N [topology]
dotnet run --project compute/MirrorWorld -- cone 60       # Cone: the single-excitation light-cone at large N
dotnet run --project compute/MirrorWorld -- spread 80     # the ballistic->diffusive crossover (the memory cut validated)
dotnet run --project compute/MirrorWorld -- regime 4      # how alive at each Q = J/gamma (the clock)
dotnet run --project compute/MirrorWorld -- seeds 4       # the palindrome p<->N-p, in the seed
dotnet run --project compute/MirrorWorld -- topo 4        # the block cut is topology-invariant; the dynamics is not
dotnet run --project compute/MirrorWorld -- scale         # the complexity wall and the block cut, across N
dotnet run --project compute/MirrorWorld -- pixel         # Pixel: every answer to the three lights asked for, the four pages that give one, their colour as glass; the four cells asked the same
dotnet run --project compute/MirrorWorld -- mirror 5      # Mirror: the fold lattice (legs exact, orbits, the price); even N adds the self-folded trace law
dotnet run --project compute/MirrorWorld -- mirror 100    # sparse memory-cut pair (1,1)/(1,N-1): N^2 cells and O(N^2) memory, fold leg exact at N=100
dotnet run --project compute/MirrorWorld -- seed 9        # Seed: the within-block endpoint-nullity surplus (no eigensolver): N-1 odd, 0 even; finite-q character stays outside; + the triple inventory and coupled-level law
dotnet run --project compute/MirrorWorld -- greyroom 6 ring   # GreyRoom: every block's Hamming window, the room (GF(p) Krylov rank, upper bound) against the ladders' C(N, k) (F171), kept/certified, the reflection's products, the Heisenberg (1, 1)
dotnet run --project compute/MirrorWorld -- blind 11   # BlindSeat: the one-seat watching's blind count (Krylov GF(p) rank), both books' uniform laws, the parity forcing, span = 1 + blind, past the wall to N=200
dotnet run --project compute/MirrorWorld -- divisor 7  # Divisor: the frozen value (F140): the rooms as the mirror's fixed-cell count, the oddness cell by cell, the rank, the four corners, the ladder, past the wall to N=20, and the two buckets
dotnet run --project compute/MirrorWorld -- atmosphere 4  # Atmosphere: the mirror's price under co-varying watchings -- every leg at the cell's Ising energy, the footprint two ways, the one-K popcounts, what the atmosphere does not see and the classes it cannot tell apart
dotnet run --project compute/MirrorWorld -- atmosphere gallery simulations/results/atmosphere_gallery.json  # the data for visualizations/ (drawn by simulations/atmosphere_gallery.py)
dotnet run --project compute/MirrorWorld -- anti 3        # the rules turned around: the anti-watched world (agreement watched) = the world read through X^N; the conserved law moves to the anti-trace
dotnet run --project compute/MirrorWorld -- group 3       # MirrorGroup + AntilinearTriangle: the D4 of signed permutations, the palindrome split, the cube of characters, the transport law, the order-16 double
dotnet run --project compute/MirrorWorld -- klein 6       # ParameterKlein: the V4 on each parameter axis; the anti-palindromic orbit shares its diagonal blocks cell for cell, the breaking lives in the cross-blocks
dotnet run --project compute/MirrorWorld -- hardness      # Hardness: the F87 bloc without a spectrum -- the K3 trio by valuation, the purity and cell rules, the trace face firing at m*=9 on the exact F117 integer
dotnet run --project compute/MirrorWorld -- router        # Router: the golden/metallic ceiling router -- the window lemma at all four offsets, the locus gating the frame, the dense W L W^-1 = -L - 2 sigma at N=5
dotnet run --project compute/MirrorWorld -- concentrator 5 # Concentrator: the site-resolved watching (the IBM_CONCENTRATOR_RELOADED cross-check); also 9 = past the wall
dotnet run --project compute/MirrorWorld -- doubleslit     # DoubleSlit: the double slit composed as Field N=1 -- humps immortal, the between (fringe) fades on e^(-2gt); meaning in DOUBLE_SLIT_TRANSLATED.md
dotnet run --project compute/MirrorWorld -- cat 4          # Cat: Schrodinger's cat as Field at N (k=N) -- branches immortal, the between dies at -2Ng (N times faster than the slit); the N-scaling
dotnet run --project compute/MirrorWorld -- spooky         # SpookyAction: the k=2 middle of the triptych -- the spook pays -2(gA+gB), the local pages (Marginal) blind to it; the one-sided watching leaves page A at I/2, as every Z profile does; only the carrier's price moves
dotnet run --project compute/MirrorWorld -- walk 60 0.10   # WalkTime: the coupling-defect walk-time step -- zero upstream, -delta/(2J) downstream, measured in the weak-watching ballistic regime
dotnet run --project compute/MirrorWorld -- walk decode   # WalkTime read backwards: the front letters, the decoder's confuser, every bond at once, the carrier table
dotnet run --project compute/MirrorWorld -- warble 8 0.15  # Warble: the cracked ring -- every pair split by 4*delta*J/N to first order, the traveling wave fully reversed near pi*N/(4*delta*J), the clock gamma-dressed on this block
dotnet run --project compute/MirrorWorld -- crack 12 0.9   # Crack: the same crack SOLVED (F160) -- the exact polynomial identity over the integers, the levels off the curve, the departure count past u = 1 by Descartes with the odd threshold straddled, past the wall to N = 1001
dotnet run --project compute/MirrorWorld -- witness        # Witness: the record reading (F135+F136) -- who records and what, families/letters/signs/prices in closed form; the anti-pointer fan-out
dotnet run --project compute/MirrorWorld -- sorting 5      # OrderSorting: the F131 order-sorting law (Theorem A) -- the conjugation identity, the four cells from twin RK4, the affine leak
dotnet run --project compute/MirrorWorld -- gammafold 3   # GammaFold: the gamma fold -- L_anti(g) = L(-g) - 2*sigma*Id, the trajectory in the price veil, a fixed-sigma formal rate translation
dotnet run --project compute/MirrorWorld -- cyclotomy 6    # Cyclotomy: path / path-rate turn fractions from N=2, physical ring k/N only from N=3; integer orders and degrees; the N=4 rows are the seam
dotnet run --project compute/MirrorWorld -- lattice 4      # Lattice: the bridged lattice of worlds -- the Klein V4 of watchings run dynamically, every edge an identity, the carried unit moving with the turn
dotnet run --project compute/MirrorWorld -- collision 30  # LevelCollision: exact equal-level triples and family inventory at the firing combs
dotnet run --project compute/MirrorWorld -- gap 30         # CollisionGap: the collision gap (F161) -- the multiplier ladder rung by rung with the gcd that kills it, and the census the law explains (2558 pairs, 2335 separating, 223 standing; the standing set splits 11 theta-mirror + 212 not, of which the twelve at EVEN n are the ROT3 ones)
dotnet run --project compute/MirrorWorld -- endcount sweep 4 ring out.csv  # EndCount over every dephasing and field pattern of the twoend family, one CSV row each (add `dephased` for the every-site-dephased part or `free=k`; `bonds=ZZ|XY|XYZ weight=w mags=m0,m1,..` leaves the Heisenberg family for other bond letters and distinct field magnitudes)
dotnet run --project compute/MirrorWorld -- endcount 12   # EndCount: the palindrome as a count of the spectrum's two ends (F158) -- the two kernels as commutators on dark and lit Pauli-string spans over GF(p), a colouring certifying, an odd word ruling out; N = 12 on 4096 columns where L has 4^12
dotnet run --project compute/MirrorWorld -- carrier      # Carrier: the census's seven far elements, their heights, their turns by P^N (+ kept, - reversed) and their sheets
dotnet run --project compute/MirrorWorld -- lettercube 4 # LetterCube: the letter cube -- the strings on the tetrahedron's lattice points, the centre, R's edges, the heights, which half-turns pair the rates, the chain's steps, the arrows of loss, gain and a thermal bath, the closure of the moves (its page instruments/LETTERCUBE.md)
dotnet run --project compute/MirrorWorld -- sextant 3    # Sextant: the cube's moves asked of three settings (Z dephasing, loss, a thermal bath) -- the fourteen named uniform moves and the search over the closure; the intertwining, the two ladders on the XY chain and, from N = 3, the ring by height parity
dotnet run --project compute/MirrorWorld -- theodolite 3  # Theodolite: site-local mirrors read off the letters -- five readings of four Heisenberg settings as binomial systems, the XY chain's two copies, and every N on seven chains (uniform, turned, periodic, silent) and five rings
# a setting of one's own, one line N BONDS RATES [JUMP [STRINGS]] or @FILE with one per line: each template on every window of the open
# chain, so a template of length N is that one string ("XXI:1,IXX:1,XIX:1" a triangle, "ZII:1" a field on site 0); JUMP one kind or
# several joined by '+', each on every site; RATES one entry per site, one integer per kind joined by '/', 0 = no jump of that kind;
# STRINGS jump strings TEMPLATE:RATE, placed as the templates are ("ZZ:9,ZX:3,ZY:3" on two sites)
dotnet run --project compute/MirrorWorld -- sextant decide 3 XX:1,XY:2,ZZ:1 1,2,1 loss   # the decision: closure, F158, the circle colour, F169, the theodolite, the odd traces
dotnet run --project compute/MirrorWorld -- sextant decide 2 XX:1,YY:1 3/1,2/1 loss+gain   # a thermal bath, cooling and heating at a different ratio on each site
dotnet run --project compute/MirrorWorld -- theodolite read 3 XX:1,YY:1,ZZ:1 1,1,1 Z     # every way the theodolite reads (site-local, relabelled, turned frame, sectors) for the Pi-reflection, the reflection and the copy
dotnet run --project compute/MirrorWorld -- endcount read 3 XX:1,YY:1,ZZ:1 1,1,1 Z       # the end count (F158), Pauli jumps: the sizes of the two spans, the two ends' bounds, the reading and, for four readings, its certificate (the colourings, the odd word, a far element or the grammar's element)
dotnet run --project compute/MirrorWorld -- sieve 3 6 Z                                  # the sieve: every bond cell of 1 to 3 terms through the stitch's local no and the every-N readers, the end count only on the rest; chain and ring verdicts, the Mixed, Residue, Law, Undecided and Read+law cells listed
dotnet run --project compute/MirrorWorld -- sieve cells 9 XXX:1,XYX:1 Z                  # one cell of one's own on chain and ring: a verdict, a letter per N and the readers that reach past the N read (its page instruments/SIEVE.md)
dotnet run --project compute/MirrorWorld -- carrier 3 XXI:3,YYI:3,ZZI:3,XIX:6,YIY:6,ZIZ:6,IXX:-2,IYY:-2,IZZ:-2,IXI:1,IIY:1 1,0,0 Z   # the end count's bounds and, where near = far = 1, the carrier string by string with its points, turns and sheets
dotnet test compute/MirrorWorld.Tests                     # the 1365-test from-below guard
```

## How to continue (future us)

Two paths are open.

**Adopt another closed form** (the original loop, for the closed-form base): find it in
`docs/ANALYTICAL_FORMULAS.md`, adopt **verbatim** (tier-tagged) into `Formulas.cs`, add a
`Program.cs` print line and a from-below assertion in `SmokeTests.cs`, then build/test/commit.
The 2026-06-28 remnant list is empty, the delta-survey SHORTLIST (F75/F76, F88b, F91-F93,
F95, F99) is home, the F87-hardness bloc landed as `Hardness.cs`, and the golden router
followed as `Router.cs`. The queue of what is not yet home lives in the main repo's arc
`mirrorworld_what_is_missing` (`compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs`, opened
2026-09-05): its opening snapshot listed thirteen registry entries that fit the genre, each with
its typed-carrier status, the 2026-09-03 F152/F153 lesson, and the rule that a form comes home only
after its registry entry has settled and its typed carrier exists (F100/F101 re-examined and OUT,
the c₁ fit is the blocker; see "Still outside" above). The same door stays open for FUTURE
registry entries: when a new F-number lands as a closed form (or as an exact
rearrangement, the operator genre), it comes home here. The 2026-08-24 adoption took the other
door, the one GammaFold's per-site turns opened: `BlindSeat` came home on the genre gate BEFORE
any F-number existed; the main repo minted F157 for the seat-cut laws the same evening, and its
scalar faces landed in `Formulas.cs` (the row above). The 2026-09-01 adoption, `Crack`, took the
registry door but in the other order: the law had been committed in two experiment pages
without a number for an afternoon, F160 was minted as an INDEX of those pages and says so (the F159
lesson: an indexing gap is not a result, so the number indexes and does not announce), and the
object came home the same evening with the identity met over the integers,
under `Cyclotomy`, a parent that is itself parentless and is not the World. The 2026-09-08
adoption, `CollisionGap`, was the arc's own head of queue and took the registry door in its
plain order, under `Crack`; the shared exact arithmetic `ModP.cs` had landed two days earlier
precisely so it and F162 would not each bring a sixth copy of the GF(p) routines, and the
cyclotomic prime search moved out of `LevelCollision`'s private half into that primitive for
the same reason. **F162 did not come with it**, and since the arc
`mirrorworld_what_is_missing` had put the two at the head together, the reason is carried here and
in that arc's `NextStep`. Its object is a resultant of Chebyshev-family polynomials over ℤ[t],
and what the world lacks is narrower than "polynomial arithmetic" but is exactly the part F162
needs: no resultant, no polynomial gcd, no general polynomial division, and no fraction arithmetic.
(The world is not innocent of the genre — `Crack` carries a full univariate `BigInteger[]` layer
with Chebyshev, Faddeev-LeVerrier, shift and Descartes; `Hardness` divides in GF(2)[x]; `Crack` and
this object both carry a rational as a reduced integer pair. None of that reaches F162's pole split,
`g_S = gcd(β_S, S_p)` and `h_S = β_S/g_S`, which wants the two operations the world has never
needed.) So it sits where F150 sits, behind primitives rather than beside its neighbour F157. Two
couplings a later adoption must know: `BlindSeat.cs` does not mention F162 at all, its 128 at
N = 9 seat 1 being **F157's** hop-2 normalisation, which F162 explicitly disclaims and which the
proof's §(a) Remark identifies as 2^(1·7) at J = 1; and the Python gate H5 in
`simulations/blind_seat_two_axes_proof.py` READS that literal out of `BlindSeat.cs`'s comment by opening the file, so editing that
comment reddens a committed gate in a different top-level tree of the same repository.
The 2026-09-30 adoption, `EndCount` (F158), came home ahead of the arc's head of queue, F151,
which stays the head. It does not go through `Block`: read block by block, the count could only
run inside a grading where F1 already forces the two ends equal, while the Pauli-string route
has no such premise, the two kernels being commutators on spans of strings for any H written in
strings and any Pauli-string jumps, and it reads the count past the witness's N = 4 on 2^N
columns. With it came two primitives the next adoptions can use: the
exact string algebra `PauliString.cs`, which any later per-string reading can use, and
`ModP.SparseRank`.

**Push the running engine** -- and here is the honest resumption point. The wall is broken and
the memory cut is validated, **but the measured transport crossover is textbook; F65 and the
asymptotic Q* slope are proven, finite Q* is tabulated through N=24, and its N≥25 fallback is
an estimate. Re-checking those readings is validation, not discovery.** The real next step is a *survey*: which OPEN question does large-N
access actually unblock -- something the project has NOT characterized at large N, neither
already-proven nor textbook? That needs the `surveying-prior-work` lens (agents over the
markdown, the F-registry, the open-arcs ledger), not a quick play. **Start there**, then build
the witness for whatever open question survives.

**First survey done (2026-06-29): Δ*(N) checked, ruled out.** The most natural candidate -- the
open `xxz_axis_handover` N→∞ limit of Δ*(N), parked precisely because it "needs N≫16 (infeasible:
dense eigh past C(N,p)~25000)" -- does NOT survive the gate. Δ* lives in the half-filling (p,p)
block (the *largest* sector, C(N,p)~2^N/√N), which IS that wall; the Cone's memory cut is
single-excitation (the *smallest* sector, N²). The 4^N→N² break is a single-excitation break,
disjoint from the half-filling frontier (Δ*, and the Galois/monodromy work). The lesson is sharp:
large-N *single-excitation* access unblocks single-excitation questions; the open frontier is
mostly multi-excitation, where the Cone gives no leverage. The survey continues.

**Second survey done (2026-07-02): the seed census -- candidate SURVIVED and was answered the
same day.** The question: does the codim-1 containment corollary's one per-N census input (a real
defective EP on the (1,2) block at each odd N) extend upward? Vetting per
the Δ* lesson: the (1,2) block is a LOW-WEIGHT sector, dim N·C(N,2) ~ N³ -- polynomial, exactly
the block-local complexity class this project's cuts name, one floor above the Cone's N². Open
(the proof itself declares it a census input), not textbook, and reachable. The answer (gate
`RealSeedCensusTests` in RCPsiSquared.Diagnostics.Tests, the PT-break count-change instrument,
immune to the closest-pair masking that defeats gap-field scans at F_53/F_116 density): **count-change
loci number 4/6/7/9 at N=5/7/9/11 across both R-parities, in q ∈ [0.2, 3] and steps of 0.01** (4/7/8/13
along the whole axis in finer steps, simulations/f89_near_axis_count.py). The grades behind the census: the literal
drop is probed exactly at N=5,7,9 and measured at N=11; the defective character is certified at N=5,7,9
and classified (a defective EP2 at each of the nine loci, no certificate) at N=11, so the N=11 census is not by
itself the corollary's full input; beyond N=11 the drop as a count is open, with the twinning degeneracy
proved over ℚ(i) at every resonant N and the twins' departure from the real axis measured at N=11 and 17,
and the character is open beyond N=11 as well. `Seed.cs` holds none of these grades; it holds the
endpoint surplus and the resonance count (r(∞) = 3·Z₃ and which N are resonant).
Honest attribution: the unlocking tool was the existing scout's exact-residual machinery on the
polynomial block, NOT the Cone; MirrorWorld's contribution was the FRAME (this survey question and
the block-local complexity insight that made "N³ is not a wall" obvious). The survey continues for
a question the Cone itself unblocks.

The discipline, both paths: **sober** (no interpretation in the code; the meaning lives in the
docs), **from-below guarded** (every number recomputed or cross-checked, a wrong one fails
loudly), **standalone** (no `RCPsiSquared.*`), **the two buckets pure** (Own vs Inherited).

**Where a new object is written down**, whichever path brought it: one line in [What is here](#what-is-here), its full account, where it needs more than a line, on its group's page in [objects/](objects/), its test class as one line in [MirrorWorld.Tests](../MirrorWorld.Tests/README.md), and its name in the MirrorWorld list of CLAUDE.md, which is local. A row of the table that grows past a line belongs on the group page.
