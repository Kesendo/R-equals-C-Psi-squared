using System.Globalization;
using MirrorWorld;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;   // dots, not commas

// ---- run mode "help": every run mode with one line (RunModes; RunModesTests holds that list against this dispatch) ----
if (args.Length > 0 && args[0] == "help")
{
    foreach (var line in RunModes.Lines()) Console.WriteLine(line);
    return;
}

// ---- run mode "pixel": every possible answer to the three lights, and the one-seat page that gives it, if one does ----
if (args.Length > 0 && args[0] == "pixel")
{
    var pw = new World();
    bool[] noYes = { false, true };
    static string Said(bool? r) => r is null ? "half" : r.Value ? "yes" : "no";
    Console.WriteLine("Pixel: which one-seat pages (2 x 2 matrices) give each of three lights a clear answer, the light taking all of the");
    Console.WriteLine("page (yes) or nothing (no)? Every answer asked for, with its colour as glass: a red lamp along x, a green one along y,");
    Console.WriteLine("a blue one along z; a light that takes nothing passes, and the colour is what passes, all three together being white.");
    Console.WriteLine("  light along x     y     z       as glass  the page that answers so");
    foreach (bool x in noYes)
        foreach (bool y in noYes)
            foreach (bool z in noYes)
                Console.WriteLine($"              {Said(x),-4}  {Said(y),-4}  {Said(z),-4}    {Pixel.Glass(x, y, z),-8}  {Pixel.Ask(pw, x, y, z)?.Shows.ToString() ?? "none"}");
    var one = Pixel.All(pw)[0];
    Console.WriteLine("The four are the letters I, X, Y and Z as matrices, a slash between the rows; X, Y and Z are the lights' own axes.");
    Console.WriteLine($"A pixel's own: {string.Join(", ", one.Own)}; inherited from the frame: {string.Join(", ", one.Inherited)}");
    Console.WriteLine("No pixels: the four cells, pages with a single entry, asked the same; the lights along x and y take half of each:");
    foreach (var cell in Pixel.Cells)
        Console.WriteLine($"              {Said(Pixel.Reaches("x", cell)),-4}  {Said(Pixel.Reaches("y", cell)),-4}  {Said(Pixel.Reaches("z", cell)),-4}    {cell}");
    return;
}

// ---- run mode "neural": the conditional F36/F37 matrix identity ----
if (args.Length > 0 && args[0] == "neural")
{
    double[,] nj = { { -0.5, -0.25 }, { 0.25, -0.25 } };
    double ns = NeuralPalindrome.Centre(2, 4);
    double[,] fixedSeat = { { -0.5, 0, 0 }, { 0, -0.25, 0 }, { 0, 0, -0.5 } };
    Console.WriteLine("F36/F37: conditional matrix identity Q J Q + J + 2s I = 0, Q² = I");
    Console.WriteLine("  constructed example: J=[[-0.5,-0.25],[0.25,-0.25]], permutation=[1,0]");
    Console.WriteLine($"  s={ns}; exact dyadic entrywise residual={NeuralPalindrome.MaxResidual(nj, [1, 0], ns)}");
    Console.WriteLine($"  closed-quadratic complex pair: {-ns} ± {Math.Sqrt(3) / 8:G17}i (no eigensolver)");
    Console.WriteLine($"  fixed-seat example: diag(-0.5,-0.25,-0.5), permutation=[1,0,2]; residual={NeuralPalindrome.MaxResidual(fixedSeat, [1, 0, 2], ns)}");
    Console.WriteLine($"  biological-parameter pair sum F37(5,10)={Formulas.F37_NeuralPairSum(5, 10):0.0}");
    Console.WriteLine("FlavorSplit: the flavor generator [[-gE+cA,-h],[h,-gI-cA]] meets F36 identically; per adjacency eigenvalue a the block -sI+[[x,-h],[h,-x]], x = (gI-gE)/2 + c a");
    var ring = new double[4, 4];
    for (int l = 0; l < 4; l++) { ring[l, (l + 1) % 4] = 0.5; ring[(l + 1) % 4, l] = 0.5; }
    Console.WriteLine($"  C_4 ring (scaled spectrum 1, 0, -1, 0), h=0.5, c=0.25, gE=1, gI=2: F36 residual={FlavorSplit.F36Residual(ring, 0.5, 0.25, 1, 2)} (exact)");
    foreach (double a in new[] { 1.0, 0.0, -1.0 })
        Console.WriteLine($"  a={a,2}: disc={FlavorSplit.Discriminant(a, 0.5, 0.25, 1, 2),8:0.0000} slow flavor={FlavorSplit.SlowFlavor(a, 0.5, 0.25, 1, 2)}" +
                          (FlavorSplit.IsOverdamped(a, 0.5, 0.25, 1, 2) ? $" rates {FlavorSplit.OverdampedRates(a, 0.5, 0.25, 1, 2)}" : FlavorSplit.IsDefective(a, 0.5, 0.25, 1, 2) ? " (Jordan block at -s)" : " (underdamped, weight 1/2)"));
    Console.WriteLine($"  reported ratio (slowest E over the faster rate of the weakest overdamped block)={FlavorSplit.ReportedRatio([1, 0, -1, 0], 0.5, 0.25, 1, 2):0.000000} (neural_flavor_rule.txt ring N=4: 2.188155)");
    Console.WriteLine($"  h=0: (gI + c a_min)/(gE - c a_max)={FlavorSplit.ZeroCrossCouplingRatio(-1, 1, 0.25, 1, 2):0.000000} (h0 control chain/ring/star: 2.333333)");
    return;
}

// ---- run mode "grow": the diagonal protocol, step 1 (the world splits) ----
// compute/MirrorWorld/README.md, "The running engine": rules 1-3 running in time. No Hamiltonian yet: a field of
// possibilities under the one question, structure (the diagonal) staying while novelty (off-diagonal)
// is culled by its disagreement. The mirror is visible in the rate ladder (k decays, N-k its twin).
if (args.Length > 0 && args[0] == "grow")
{
    const int gn = 2;
    const double gg = 0.5, dt = 0.05;
    const int ticks = 20;
    var gworld = new World();
    var field = new Field(gworld, gn, gg);
    field.SeedUniform();

    Console.WriteLine("the world splits (diagonal protocol, step 1 -- rules 1-3 in time)");
    Console.WriteLine($"  source compute/MirrorWorld/README.md (The running engine); N={gn}, gamma={gg}, dt={dt}");
    Console.WriteLine("  rule 2, the one question: how much do two possibilities disagree? more disagreement, faster fade.");
    Console.WriteLine("  structure = the diagonal (k=0) that stays; novelty = the off-diagonal that is culled.");
    Console.WriteLine($"  the knower's cut: {field.AliveCount} alive (upper triangle, stepped), {field.ImmortalCount} immortal (k=0, held), {field.AliveCount} mirrored (rho=rho-dagger) -- only {field.AliveCount} of {field.Dim * field.Dim} cells run.");
    Console.WriteLine($"  {"t",4} {"structure",9} {"novelty",9}   {string.Join(" ", Enumerable.Range(0, gn + 1).Select(k => $"k={k}".PadLeft(7)))}");
    for (int tick = 0; tick <= ticks; tick++)
    {
        var byK = field.WeightByDisagreement();
        Console.WriteLine($"  {field.T,4:0.00} {field.Structure,9:0.000} {field.Novelty,9:0.000}   {string.Join(" ", byK.Select(v => v.ToString("0.000").PadLeft(7)))}");
        field.Step(dt);
    }
    Console.WriteLine("  structure held flat (k=0 costs nothing); novelty fell, k=2 twice as fast as k=1 -- the mirror in the rates.");
    Console.WriteLine("  (step 2 -- run `-- live` -- adds the inner restlessness: novelty BORN from structure.)");
    return;
}

// ---- run mode "live": the diagonal protocol, step 2 (the world lives) ----
// The empty world's watching plus the inner restlessness: H (a flip-flop on the bond) makes coherence out
// of population -- novelty BORN from structure (rule 4) -- while the watching culls it. Novelty no longer
// only fades; it is born and culled, and the populations relax to a living balance.
if (args.Length > 0 && args[0] == "live")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 2;
    string gtopo = args.Length > 2 ? args[2] : "chain";
    const double gj = 1.0, gg = 0.5, dt = 0.05;
    const int ticks = 40;
    var lworld = new World();
    var rest = new Restless(lworld, gn, gj, gg, Topology.Named(gtopo, gn));
    rest.Seed(1);                                   // |0...01>, one excitation at one end (block (1,1))

    Console.WriteLine("the world lives (diagonal protocol, step 2 -- the inner restlessness)");
    Console.WriteLine($"  source compute/MirrorWorld/README.md (The running engine); N={gn}, topology={gtopo}, J={gj}, gamma={gg}, dt={dt}");
    Console.WriteLine("  rule 4, the inner motion: H (the flip-flop bond) makes coherence out of population --");
    Console.WriteLine("  novelty BORN from structure, then culled by the watching. seed = |0...01>, one excitation.");
    Console.WriteLine($"  cut (c): the loop stays in joint-popcount block (1,1) -- {rest.AliveCount} of {rest.Dim * rest.Dim} cells run, {rest.ForbiddenCount} forbidden (F63). the k=1 coherences are outside this block, never computed.");
    Console.WriteLine($"  {"t",4} {"structure",9} {"novelty",9}   {string.Join(" ", Enumerable.Range(0, gn + 1).Select(k => $"k={k}".PadLeft(7)))}");
    for (int tick = 0; tick <= ticks; tick++)
    {
        var byK = rest.WeightByDisagreement();
        Console.WriteLine($"  {rest.T,4:0.00} {rest.Structure,9:0.000} {rest.Novelty,9:0.000}   {string.Join(" ", byK.Select(v => v.ToString("0.000").PadLeft(7)))}");
        rest.Step(dt);
    }
    Console.WriteLine("  novelty rose from 0 (born by H from the population), churned, then damped -- the living");
    Console.WriteLine("  balance: the excitation spreads over the chain toward 1/N per site (structure persists, redistributed).");
    return;
}

// ---- run mode "concentrator": the site-resolved rate cross-check (IBM Concentrator Reloaded 7a) ----
// A standalone continuous-Lindblad comparator for experiments/hardware/IBM_CONCENTRATOR_RELOADED.md stage 7a. The
// flown design Trotterizes the isotropic Heisenberg bond exp(-i*0.05*(XX+YY+ZZ)) with a per-step Z-sink of
// off-diagonal retention e^-0.05; here we integrate the EXACT continuous Lindblad rho-dot = -i[H,rho] +
// sum_l gamma_l D_Zl[rho] to the SAME depth grid and read the payload coherence 2|<0..0|rho|0..0,1@payload>|
// (= |<X_p>+i<Y_p>|). Three arms -- 0 (no sink), E (far-edge sink), MP (on-payload sink) -- the paired-ratio
// ln-slope over the grid, and the verdict slope(MP)-slope(E) vs the pre-registered central -0.07325/step.
// Convention, read from Restless + Pair and pinned in ConcentratorTests: hopping J=2 gives the unit-Pauli XY
// bond (XX+YY), zz=1 the isotropic Heisenberg ZZ; gamma_sink=0.5 gives per-step retention e^-2*gamma*dt =
// e^-0.05 at dt=0.05 (Pair rate -2*gamma*k). Runs at N=5 (the flight) and past the N=8 wall at N=9 (bonus).
if (args.Length > 0 && args[0] == "concentrator")
{
    int cn = args.Length > 1 ? int.Parse(args[1]) : 5;
    const double jHop = 2.0, gSink = 0.5, stepT = 0.05;
    const int subPerStep = 50;                       // RK4 substeps per Trotter-step interval (continuous limit)
    int[] grid = { 1, 2, 3, 4, 6, 8 };
    int[] gridNoDeep = { 1, 2, 3, 4 };
    int payload = cn / 2;                            // center site (N=5 -> 2, N=9 -> 4)
    int edge = 0;                                    // the far-edge sink site (design arm E)
    var cworld = new World();

    double[] Arm(int? sinkSite, double zz)
    {
        var g = new double[cn];
        if (sinkSite is int ss) g[ss] = gSink;
        var r = new Restless(cworld, cn, jHop, 0.0, Topology.Chain(cn), siteGammas: g, zz: zz);
        int pIdx = 1 << payload;
        r.Seed(0, 0.5); r.Seed(pIdx, 0.5); r.SeedCoherence(0, pIdx, 0.5);   // |+> on payload, |0> elsewhere
        double dt = stepT / subPerStep;
        var coh = new List<double>();
        int gi = 0;
        for (int step = 1; step <= grid[^1]; step++)
        {
            for (int s = 0; s < subPerStep; s++) r.Step(dt);
            if (gi < grid.Length && step == grid[gi]) { coh.Add(2.0 * r[0, pIdx].Magnitude); gi++; }
        }
        return coh.ToArray();
    }

    static double SlopeLnR(double[] ca, double[] c0, int[] gr)
    {
        int m = gr.Length; double sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (int i = 0; i < m; i++)
        {
            double x = gr[i], y = Math.Log(ca[i] / c0[i]);   // x = step number -> slope is PER STEP
            sx += x; sy += y; sxx += x * x; sxy += x * y;
        }
        return (m * sxy - sx * sy) / (m * sxx - sx * sx);
    }
    static double[] Pick(double[] full, int[] grid, int[] want)
    {
        var outp = new double[want.Length];
        for (int i = 0; i < want.Length; i++) outp[i] = full[Array.IndexOf(grid, want[i])];
        return outp;
    }
    static string Sg(double v) => (v < 0 ? "-" : "+") + Math.Abs(v).ToString("0.000000");   // clean forced sign

    Console.WriteLine("the site-resolved rate cross-check (IBM Concentrator Reloaded 7a, continuous-Lindblad)");
    Console.WriteLine($"  source experiments/hardware/IBM_CONCENTRATOR_RELOADED.md; N={cn}, payload |+> on site {payload}, others |0>");
    Console.WriteLine($"  H = sum_bonds (XX+YY+ZZ) [hopping J={jHop} -> unit-Pauli XY, zz=1 isotropic]; watching D_Z, gamma_sink={gSink}");
    Console.WriteLine($"  arm 0: no sink; arm E: sink on far edge site {edge}; arm MP: sink on payload site {payload}");
    Console.WriteLine($"  observable coh_a(t) = 2|rho[0, 1<<{payload}]| = |<X_{payload}>+i<Y_{payload}>|; grid (Trotter steps) = [{string.Join(",", grid)}], t = 0.05*step");
    Console.WriteLine($"  continuous limit: {subPerStep} RK4 substeps per step (dt = {stepT / subPerStep})");
    Console.WriteLine();

    var c0 = Arm(null, 1.0);
    var cE = Arm(edge, 1.0);
    var cMP = Arm(payload, 1.0);
    Console.WriteLine($"  {"step",4} {"coh_0",9} {"coh_E",9} {"coh_MP",9} {"R_E=E/0",9} {"R_MP=MP/0",10}");
    for (int i = 0; i < grid.Length; i++)
        Console.WriteLine($"  {grid[i],4} {c0[i],9:0.00000} {cE[i],9:0.00000} {cMP[i],9:0.00000} {cE[i] / c0[i],9:0.00000} {cMP[i] / c0[i],10:0.00000}");

    double sE = SlopeLnR(cE, c0, grid), sMP = SlopeLnR(cMP, c0, grid), diff = sMP - sE;
    double sE4 = SlopeLnR(Pick(cE, grid, gridNoDeep), Pick(c0, grid, gridNoDeep), gridNoDeep);
    double sMP4 = SlopeLnR(Pick(cMP, grid, gridNoDeep), Pick(c0, grid, gridNoDeep), gridNoDeep);
    Console.WriteLine();
    Console.WriteLine($"  slope(E)  = {sE,+10:0.000000}/step   slope(MP) = {sMP,+10:0.000000}/step");
    Console.WriteLine($"  slope(MP) - slope(E) = {diff,+10:0.000000}/step   (no-deep, steps 1-4: {sMP4 - sE4,+10:0.000000})");
    Console.WriteLine($"  coh_0 at step 8 (t=0.4) = {c0[^1]:0.00000}   (design clean anchor ~0.456)");

    if (cn == 5)
    {
        // isolate the ZZ contribution: rerun XY-only (zz=0) and compare the contrast
        var c0x = Arm(null, 0.0); var cEx = Arm(edge, 0.0); var cMPx = Arm(payload, 0.0);
        double diffXY = SlopeLnR(cMPx, c0x, grid) - SlopeLnR(cEx, c0x, grid);
        Console.WriteLine();
        Console.WriteLine("  cross-check vs the pre-registered design (experiments/hardware/IBM_CONCENTRATOR_RELOADED.md 7a):");
        Console.WriteLine($"    design flown Trotter (J*dt=0.05)  slope(MP)-slope(E) = -0.073249/step (recorded -0.07325)");
        Console.WriteLine($"    this continuous Heisenberg (zz=1) slope(MP)-slope(E) = {Sg(diff)}/step");
        Console.WriteLine($"    Trotter gap (continuous - flown)  = {Sg(diff - (-0.073249))}/step  (O((J*dt)^2) ~ 0.0025 bound)");
        Console.WriteLine($"    XY-only (zz=0) contrast           = {Sg(diffXY)}/step  -> ZZ shifts it by {Sg(diff - diffXY)} (tiny)");
        Console.WriteLine($"    far-sink leakage slope(E)         = {Sg(sE)}/step  (design -0.00029, null-consistency)");
    }
    else
    {
        Console.WriteLine();
        Console.WriteLine($"  N={cn} is past the N=8 spectrum wall; the site contrast is still a small block-local run (100 alive cells).");
        Console.WriteLine($"    site contrast slope(MP)-slope(E) = {Sg(diff)}/step; far-sink slope(E) = {Sg(sE)}/step (leakage).");
    }
    return;
}

// ---- run mode "mirror": the first mirror in the world of mirrors ----
// The fold-lattice legs (adopted 2026-07-03) as exact entry-wise rearrangements: no eigensolver, the
// mirror checked cell by cell. Then the play: orbits, the self-folded price, and the trajectory fold
// (the mirror shows the partner block running backward, paid at the deepest rate 2*N*gamma).
if (args.Length > 0 && args[0] == "mirror")
{
    int mn = args.Length > 1 ? int.Parse(args[1]) : 5;
    const double mj = 1.0, mg = 0.5;
    var mworld = new World();
    var mirror = new Mirror(mworld, mn, mj, mg);

    Console.WriteLine("the first mirror in the world of mirrors (the fold lattice, adopted 2026-07-03)");
    Console.WriteLine($"  source docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md section 7; N={mn}, J={mj}, gamma={mg}, price=2*N*gamma={mirror.Price}");
    Console.WriteLine("  three legs on the block lattice, each an EXACT entry-wise identity (no eigensolver):");
    Console.WriteLine("    t (swap bra/ket, keep spectrum), f_P (flip bra), f_Q (flip ket) -- the folds pay lambda -> -lambda - price.");

    if (mn > 8)
    {
        // past the wall: the full lattice is out of reach (half-filling is exponential), but the
        // memory-cut pair is not: block (1,1) is N^2 and its fold partner (1,N-1) -- one hole against
        // one excitation -- is N^2 too. The mirror walks where the spectrum died at N=8.
        Console.WriteLine();
        Console.WriteLine($"  N={mn} is past the wall (the spectrum died at N=8). The memory-cut pair stays small:");
        var (res, dim) = mirror.PastTheWallResidual();
        Console.WriteLine($"  block (1,1) and its fold partner (1,{mn - 1}) -- one hole against one excitation -- are BOTH {dim} = N^2,");
        Console.WriteLine($"  and the fold leg holds cell by cell: worst residual {res:E1}  (the mirror does not care about the wall).");
        var (wts, wnx, wnw, wworst) = mirror.PastTheWallTrajectory(dt: 0.002, ticks: 100);
        Console.WriteLine();
        Console.WriteLine($"  the trajectory fold past the wall: x forward in (1,1), w BACKWARD in (1,{mn - 1}); |w|/|x| = exp(price*t):");
        Console.WriteLine($"  {"t",6} {"|x|",12} {"|w|",14} {"|w|/|x|",14} {"exp(price*t)",14}");
        foreach (int tick in new[] { 0, 25, 50, 75, 100 })
            Console.WriteLine($"  {wts[tick],6:0.000} {wnx[tick],12:0.000000} {wnw[tick],14:0.000E+0} {wnw[tick] / wnx[tick],14:0.000E+0} {Math.Exp(mirror.Price * wts[tick]),14:0.000E+0}");
        Console.WriteLine($"  two independent runs, worst relative mismatch {wworst:E1}.");
        Console.WriteLine("  the fold partner of the memory cut is again a memory cut: the mirror maps small blocks to small");
        Console.WriteLine("  blocks; this sparse path uses O(N^2) memory (N=100 shown). The wall belonged to the full spectrum.");
        return;
    }

    // 1. the legs, checked cell by cell over the whole lattice
    double wT = 0, wP = 0, wQ = 0, wK = 0;
    for (int p = 0; p <= mn; p++)
        for (int q = 0; q <= mn; q++)
        {
            wT = Math.Max(wT, mirror.TransposeResidual(p, q));
            wP = Math.Max(wP, mirror.BraFoldResidual(p, q));
            wQ = Math.Max(wQ, mirror.KetFoldResidual(p, q));
            wK = Math.Max(wK, mirror.KleinResidual(p, q));
        }
    Console.WriteLine($"  all {(mn + 1) * (mn + 1)} blocks: worst residual t={wT:E1}, f_P={wP:E1}, f_Q={wQ:E1}, Klein={wK:E1}  (exact zeros: the mirror is a rearrangement, not an approximation)");

    // 2. the orbit map: the lattice folds to a fundamental domain (~1/8)
    Console.WriteLine();
    Console.WriteLine($"  the lattice folds: {(mn + 1) * (mn + 1)} blocks -> {mirror.OrbitCount()} orbits (representative per cell; '-' marks one fold, spectrum paid):");
    for (int p = 0; p <= mn; p++)
    {
        var row = new List<string>();
        for (int q = 0; q <= mn; q++)
        {
            var (rp, rq, par) = mirror.Representative(p, q);
            row.Add($"{rp}{rq}{(par == 1 ? "-" : " ")}");
        }
        Console.WriteLine($"    p={p}:  {string.Join(" ", row)}");
    }

    // 3. the self-folded price (even N): a block that is its own mirror pays out of its own trace
    if (mn % 2 == 0)
    {
        Console.WriteLine();
        Console.WriteLine($"  self-folded blocks (q=N/2): trace L = -(price/2)*dim, no computation needed:");
        for (int p = 0; p <= mn; p++)
        {
            var (tr, law) = mirror.SelfFoldedTrace(p);
            Console.WriteLine($"    (p={p}, q={mn / 2}): trace = {tr,10:0.000}  law = {law,10:0.000}  match {(Math.Abs(tr - law) < 1e-9 ? "exact" : "BROKEN")}");
        }
    }

    // 4. the trajectory fold: the mirror shows the partner running backward, at the price
    Console.WriteLine();
    var (ts, nx, nw, worst) = mirror.TrajectoryFold(1, 2, dt: 0.01, ticks: 200);
    Console.WriteLine($"  the trajectory fold on block (1,2) -> partner ({1},{mn - 2}): x runs forward under L(1,2),");
    Console.WriteLine($"  w runs the partner BACKWARD (w-dot = -L(1,{mn - 2}) w); the mirror predicts w(t) = exp(price*t) * fold(x(t)).");
    Console.WriteLine($"  {"t",5} {"|x| (decays)",13} {"|w| (grows)",13} {"|w|/|x|",12} {"exp(price*t)",13}");
    foreach (int tick in new[] { 0, 40, 80, 120, 160, 200 })
        Console.WriteLine($"  {ts[tick],5:0.0} {nx[tick],13:0.000000} {nw[tick],13:0.000} {nw[tick] / nx[tick],12:0.000} {Math.Exp(mirror.Price * ts[tick]),13:0.000}");
    Console.WriteLine($"  two independent runs, compared tick by tick: worst relative mismatch {worst:E1} (RK4 tolerance).");
    Console.WriteLine("  the mirror trades decay for growth and the exchange rate is the deepest rate in the world.");
    Console.WriteLine("  (states and their mirrors live here; the paths -- braid, monodromy -- stay in the main repo: a catalog cannot hold a way.)");
    return;
}

// ---- run mode "collision": the level-collision law (F129, the six-cosine sibling) ----
// Seed asks which triples sum to ZERO (resonance); this asks which triples sum to EACH OTHER
// (coincidence): clean triples with equal levels exist iff 3|n (n >= 9) or 10|n (n >= 20), else the
// level map is injective (mod-p distinctness over two primes = proof grade there). The pentagon walks
// the 10|n door alone, unchained from the 15|n of the three-cosine world. Adopted 2026-07-14.
if (args.Length > 0 && args[0] == "collision")
{
    int cn = args.Length > 1 ? int.Parse(args[1]) : 30;
    var cworld = new World();
    Console.WriteLine("the level-collision law (F129, the six-cosine sibling of the seed world -- adopted 2026-07-14)");
    Console.WriteLine("  sources docs/proofs/PROOF_F129_LEVEL_COLLISION_LAW.md + simulations/f129_level_collision_law.py");
    Console.WriteLine("  + the inventory experiments/spectral/F129_FAMILY_INVENTORY.md, counts derived in");
    Console.WriteLine("  docs/proofs/PROOF_F129_FAMILY_INVENTORY_COUNTS.md (gate simulations/f129_family_inventory.py)");
    Console.WriteLine("  Seed asks which triples sum to ZERO (resonance); this asks which triples sum to EACH OTHER");
    Console.WriteLine("  (coincidence). The law: distinct CLEAN triples with equal levels exist iff 3|n (n>=9) or 10|n");
    Console.WriteLine("  (n>=20); away from both the level map is INJECTIVE (mod-p distinctness = proof grade). The");
    Console.WriteLine("  pentagon walks the 10|n door alone, unchained from the 15|n that held it at three cosines.");
    Console.WriteLine();
    Console.WriteLine($"  {"n",3} {"verdict",-10} {"clean",6} {"pairs",6} {"disj",5} {"ov1",4} {"inv",6}   example collision");
    int lastFiring = 0;
    for (int n = 5; n <= cn; n++)
    {
        var census = new LevelCollision(cworld, n).Census();
        if (census.Fires) lastFiring = n;
        string verdict = !census.Fires ? "INJECTIVE"
                       : n % 30 == 0 ? "3|n+10|n"
                       : n % 3 == 0 ? "3|n"
                       : "10|n";
        string example = census.ExampleA is { } ea && census.ExampleB is { } eb
            ? $"({ea.Item1},{ea.Item2},{ea.Item3}) ~ ({eb.Item1},{eb.Item2},{eb.Item3})"
            : "-";
        var inv = LevelCollision.InventoryOf(n);
        bool mismatch = (census.CollidingPairs > 0) != census.Fires;
        bool invMismatch = inv.Total != census.CollidingPairs
                        || inv.Disjoint != census.DisjointPairs || inv.Overlap1 != census.Overlap1Pairs;
        Console.WriteLine($"  {n,3} {verdict,-10} {census.CleanCount,6} {census.CollidingPairs,6} " +
                          $"{census.DisjointPairs,5} {census.Overlap1Pairs,4} {inv.Total,6}   {example}" +
                          $"{(mismatch ? "   LAW MISMATCH" : "")}{(invMismatch ? "   INVENTORY MISMATCH" : "")}");
    }
    Console.WriteLine();
    Console.WriteLine($"  law over 5..{cn}: {(LevelCollision.LawHolds(5, cn) ? "HOLDS (firing set = predicted set)" : "BROKEN")}");
    Console.WriteLine($"  sub-law (overlap-1 forces 3|n): {(LevelCollision.SubLawHolds(5, cn) ? "HOLDS" : "BROKEN")}");
    Console.WriteLine($"  mechanism anchors (n=15 four R3 cycles; n=20 R5 pair + zero mode): {(LevelCollision.AnchorsExact() ? "EXACT" : "BROKEN")}");
    Console.WriteLine();
    Console.WriteLine("  the family inventory (adopted 2026-07-15, derived closed forms; inv = their sum above):");
    Console.WriteLine("  thirteen families A..M by minimal-piece decomposition; degree counts the freedom (free labels");
    Console.WriteLine("  + the d=2 s-line: A two labels, B label*s-line, C..H linear, sporadics constant); M = 40 + 0 + 60");
    Console.WriteLine("  over the three CDK order-210 types, the middle one impossible (one axis-fixed vertex).");
    if (lastFiring > 0)
    {
        Console.WriteLine($"  breakdown at n = {lastFiring}:");
        foreach (LevelCollision.CollisionFamily f in Enum.GetValues<LevelCollision.CollisionFamily>())
        {
            long c = LevelCollision.FamilyCount(f, lastFiring);
            if (c > 0)
                Console.WriteLine($"    {f}: {c,6}   (door {LevelCollision.FamilyDoor(f)}|n, " +
                                  $"{(LevelCollision.FamilySharesAMode(f) ? "shares a mode" : "disjoint")})");
        }
    }
    Console.WriteLine();
    Console.WriteLine("  boundary: the physical Gram decoupling at these collisions (F130, B(tau,sigma) = 0) is an");
    Console.WriteLine("  eigen-story and stays in the main repo (inspect --root crosstriple); the n <= 210 census");
    Console.WriteLine("  stays with the committed gate (the corner closed empty 2026-07-15; law unconditional).");
    return;
}

// ---- run mode "gap": the collision gap -- what two agreeing levels do as the road moves ----
if (args.Length > 0 && args[0] == "gap")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 30;
    if (gn < 9) { Console.WriteLine("the smallest firing comb is n = 9; below it there is no collision to have a gap"); return; }
    Console.WriteLine("the collision gap (F161, what the crack's road does to a level collision -- adopted 2026-09-08)");
    Console.WriteLine("  sources docs/proofs/PROOF_COLLISION_GAP_ODD_ORDERS.md + experiments/spectral/THE_COMB_ON_THE_ROAD.md");
    Console.WriteLine("  (gate simulations/collision_gap_odd_orders.py)");
    Console.WriteLine("  A level moves as E_k(u) = 2cos(theta) + sum_m d_m u^m at the CHAIN end u = 0. Each computed");
    Console.WriteLine("  coefficient reads ONE comb under an integer multiplier: odd orders on X_2j = -M_{n+2j}, even");
    Console.WriteLine("  orders on M_{2j+1}. The GCD gives a sufficient kill route: the multiplier is an automorphism");
    Console.WriteLine("  of Q(zeta_2n) iff gcd(n+2j, 2n) = 1, at odd n iff gcd(j, n) = 1, and an automorphism carries");
    Console.WriteLine("  the collision DeltaM_1 = 0 onto the rung and kills it. Rung j = 0 is never one, and that is the");
    Console.WriteLine("  rung which leaves the first order standing. At EVEN n nothing reaches the X ladder and the ROT3");
    Console.WriteLine("  shape carries the vanishing instead, forced at 3 not dividing j -- one direction only.");
    Console.WriteLine();
    Console.WriteLine("  the gcd ladder, rung by rung (kill = forced zero; open = this route does not decide):");
    Console.WriteLine($"  {"n",3} {"j=1",7} {"j=2",7} {"j=3",7} {"j=4",7}   first unforced   route");
    foreach (int n in new[] { 9, 12, 15, 18, 20, 21, 24, 27, 30 })
    {
        if (n > gn) break;
        string cells = "";
        for (int j = 1; j <= 4; j++) cells += $" {(CollisionGap.GaloisKillsOddRung(n, j) ? "kill" : "open"),6}";
        bool byGcd = n % 2 == 1;
        bool byShape = !byGcd && n % 3 == 0;
        string route = byGcd ? "gcd (Theorem D)" : byShape ? "shape (the ROT3 rung lemma)" : "neither (no ROT3 triple)";
        string first = byGcd ? CollisionGap.FirstUnforcedOddRungByGcd(n).ToString()
                     : byShape ? CollisionGap.FirstUnforcedRungByShape().ToString()
                     : "-";
        Console.WriteLine($"  {n,3}{cells}   {first,15}   {route}");
    }
    Console.WriteLine("  at an even comb every multiplier n+2j is even, so the gcd route kills nothing and the column");
    Console.WriteLine("  reads open throughout; the three in its first-unforced cell is the SHAPE's, not the gcd's,");
    Console.WriteLine("  and the two are one mechanism read at two resolutions (Corollary G), not two mechanisms.");
    Console.WriteLine("  n = 20 has NEITHER: the shape needs 3|n to have a triple to speak about, and it is the one");
    Console.WriteLine("  firing modulus here with 3 not dividing n. Nothing is missing -- no pair stands there.");
    Console.WriteLine();
    Console.WriteLine("  the modular census (pairs = LevelCollision's own colliding pairs; exact criteria in the proof):");
    Console.WriteLine($"  {"n",3} {"pairs",6} {"separate",9} {"stand",6} {"mirror",7} {"non-mir",8} {"c2=0",5} {"bound",6}");
    int tp = 0, ts = 0, tst = 0, tm = 0, tnm = 0, tc2 = 0;
    foreach (int n in new[] { 9, 12, 15, 18, 20, 21, 24, 27, 30 })
    {
        if (n > gn) break;
        var c = CollisionGap.CensusOf(n);
        long bound = CollisionGap.SecondOrderZeroLowerBound(n);
        Console.WriteLine($"  {n,3} {c.Pairs,6} {c.Separating,9} {c.Standing,6} {c.StandingMirror,7} {c.StandingNonMirror,8} {c.SecondOrderZero,5} {bound,6}{(c.SecondOrderZero < bound ? "   BOUND VIOLATED" : "")}");
        tp += c.Pairs; ts += c.Separating; tst += c.Standing;
        tm += c.StandingMirror; tnm += c.StandingNonMirror; tc2 += c.SecondOrderZero;
    }
    Console.WriteLine($"  tot {tp,6} {ts,9} {tst,6} {tm,7} {tnm,8} {tc2,5}");
    Console.WriteLine("  the standing set splits by ARGUMENT: the mirror column is carried term by term (sigma = n - tau,");
    Console.WriteLine("  no shape needed, and one of the eleven is not ROT3 at all). It is all EVEN, and that is a theorem:");
    Console.WriteLine("  at an odd comb the reflection flips every eta, so o_sigma = 3 - o_tau and DeltaX_0 cannot vanish,");
    Console.WriteLine("  while DeltaX_2 is dead by Theorem D -- both halves are needed, c_1 running on their difference.");
    Console.WriteLine("  Of the non-mirror column the twelve at EVEN n need TWO facts, not one: the ROT3 shape kills c_3");
    Console.WriteLine("  and a parity match kills c_1, the shape alone leaving the first order standing (58 pairs of this");
    Console.WriteLine("  census are fully shaped and separate anyway). The odd-n rest, 200 of the 223,");
    Console.WriteLine("  stand on rung j = 0, which the gcd never reaches: their two triples happen to carry the SAME");
    Console.WriteLine("  odd-label count, and nothing here forces that.");
    Console.WriteLine("  the global gcd route for c2 splits by 3|n and not by parity: its rung is m = 3, so the gcd");
    Console.WriteLine("  kills it exactly where 3 does not divide n, which here is n = 20 alone (all 20 pairs). The 40");
    Console.WriteLine("  at n = 30 are family C's 3-free minimal pieces under Corollary G's LOCAL criterion;");
    Console.WriteLine("  that decomposition check stays in the proof and is not run here.");
    Console.WriteLine();
    var gap = new CollisionGap(new Crack(new Cyclotomy(), gn - 1, 0));
    Console.WriteLine($"    own       (left) : {string.Join(", ", gap.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join("; ", gap.Inherited)}");
    Console.WriteLine();
    Console.WriteLine("  boundary: the multipliers' PARITY is a theorem at every order, their RANGE is not, so nothing");
    Console.WriteLine("  past the fifth is offered; d_4 is computed in the proof and not carried; the sharp piece");
    Console.WriteLine("  criterion needs F129's label and orbit engines and stays in its proof, so what comes home at");
    Console.WriteLine("  second order is the BOUND its families C and L force. The ring end (F160 Theorem E) is a");
    Console.WriteLine("  different object and nothing transfers.");
    return;
}

// ---- run mode "seed": the within-block self-dual seed (the shadow's source, as a count) ----
// Mirror gave the BETWEEN-block folds; this gives the WITHIN-block self-duality they leave untouched:
// the endpoint-nullity surplus associated with the self-dual seed problem. Held as a COUNT, no
// eigensolver (F89's rank identity over GF(p)): N-1 at odd N and 0 at even N. The finite-q locus,
// literal real-count drop, shadow and Jordan character stay in the main repo. Adopted 2026-07-07.
if (args.Length > 0 && args[0] == "seed")
{
    int sn = args.Length > 1 ? int.Parse(args[1]) : 9;
    const double sg = 0.5;
    var sworld = new World();
    Console.WriteLine("the within-block self-dual seed (the shadow's source, as a count -- adopted 2026-07-07)");
    Console.WriteLine("  sources experiments/spectral/F89_SEED_EXISTENCE_REDUCTION.md + docs/proofs/PROOF_CODIM1_BY_ADDITIVITY.md");
    Console.WriteLine("  Mirror holds the between-block folds; this holds the endpoint-nullity surplus beside the seed problem.");
    Console.WriteLine("  It is a rank identity only, with no eigensolver and no finite-q Jordan verdict:");
    Console.WriteLine("  surplus = r(0+) - r(inf) for the pencil A + q*C.");
    Console.WriteLine();
    Console.WriteLine($"  {"N",3} {"dim",5} {"r(inf)",7} {"r(0+)",6} {"surplus",8} {"N-1",4} {"Z3",3} {"CJ",4} {"parity",7}   rungs (n_diff: dim, nullity)");
    for (int n = 3; n <= sn; n++)
    {
        var seed = new Seed(sworld, n, sg);
        var (rInf, r0, surplus, parts) = seed.Count();
        int dim = parts.Sum(pp => pp.Dim);
        string par = n % 2 == 1 ? "ODD" : "EVEN";
        string ps = string.Join("  ", parts.Select(pp => $"[{pp.NDiff}: {pp.Dim},{pp.Nullity}]"));
        string flag = surplus == n - 1 ? "= N-1" : surplus == 0 ? "ZERO" : "??";
        int z3 = Seed.Z3FromRInf(rInf);   // throws loudly if r(inf) ever stops being 3*Z3
        string cj = n % 2 == 1 ? (Seed.Z3ClosedFormOdd(n) == z3 ? "ok" : "??") : "-";
        Console.WriteLine($"  {n,3} {dim,5} {rInf,7} {r0,6} {surplus,8} {n - 1,4} {z3,3} {cj,4} {par,7}   {ps}  <- {flag}");
    }
    Console.WriteLine();
    Console.WriteLine("  Surplus N-1 at odd N, 0 at even N. Reading it as a literal finite-q loss and classifying");
    Console.WriteLine("  the collision require the main repo's spectral and EpCharacter gates; they are not outputs here.");
    Console.WriteLine();
    Console.WriteLine("  the resonance count, closed (adopted 2026-07-12): r(inf) = 3*Z3 at EVERY N (cyclotomic, exact);");
    Console.WriteLine("  at odd N the Conway-Jones form Z3 = (N-1)/2 + [3|n](n/3-2) + 2[15|n] (CJ column; ROT3 multiplicity");
    Console.WriteLine($"  verified, not derived). RESONANT (odd N) iff 3 | N+1 and N >= 11: next after 17 is 23, not 29. In range:");
    var res = Enumerable.Range(3, Math.Max(0, sn - 2)).Where(Seed.IsResonant);
    Console.WriteLine($"  resonant N = [{string.Join(", ", res)}]; N = 8 is the smallest EVEN N with resonances (Z3 = 2), seedless.");
    Console.WriteLine();
    Console.WriteLine("  the coupled-level law (adopted 2026-07-12, the 10d section of the same doc): each vanishing triple's");
    Console.WriteLine("  pair block is X = a*[[1,1,0],[1,2,1],[0,1,1]], spec (3,1,0) structural, so spec(X) = (3a, a, 0) with");
    Console.WriteLine("  a*n = 12 - sum lam^2: an INTEGER for the paired families -- 6 (ROT3) and 8 (PENT), pair levels");
    Console.WriteLine("  (18/n, 6/n) and (24/n, 8/n). TRIV is self-mirror, unpaired. The triples, exact (cyclotomic GF(p),");
    Console.WriteLine("  two primes; the tie column checks #triples = Z3 = r(inf)/3 against the independent rank count):");
    var (hi, lo, zr) = Seed.CouplingShapeSpectrum();   // throws if x(x-1)(x-3) ever stops being the shape's char poly
    Console.WriteLine($"  coupling shape spec = ({hi}, {lo}, {zr}) = roots of x^3 - 4x^2 + 3x, verified in integers");
    for (int n = 3; n <= sn; n++)
    {
        var seed = new Seed(sworld, n, sg);
        var triples = seed.VanishingTriples();
        if (triples.Length == 0) continue;
        int z3 = Seed.Z3FromRInf(seed.Count().RInf);
        string tie = triples.Length == z3 ? "ties" : "?? MISMATCH";
        string inv = string.Join("  ", triples.Select(t => $"{{{t.K1},{t.K2},{t.K3}}}{t.Family switch { TripleFamily.Triv => "T", TripleFamily.Rot3 => "R", TripleFamily.Pent => "P", _ => "?" }}"));
        Console.WriteLine($"  N={n,2} (n={n + 1,2}): {triples.Length} triple(s) {tie} Z3={z3}   {inv}");
    }
    Console.WriteLine("  (T = TRIV self-mirror, R = ROT3 pair levels (18/n, 6/n), P = PENT pair levels (24/n, 8/n))");
    return;
}

// ---- run mode "cyclotomy": the lattice our angles are forced onto ----
// Not a law about the world but a PREDICATE over one axis of it, which is why the object's Inherited
// is empty and its parent is null. What is ours is the turn fractions: Dirichlet ends put a single
// excitation on k*pi/(N+1), a ring on 2*pi*k/N. What is not ours is everything the arithmetic then
// says about them. The two are printed side by side so the seam is visible, and the seam is the
// point: at N=4 the ring's angles are all rational and the path's rate angles are not, one N, two
// boundary conditions, opposite verdicts. Every column below is an integer; no cosine is evaluated.
if (args.Length > 0 && args[0] == "cyclotomy")
{
    int cnMax = args.Length > 1 ? int.Parse(args[1]) : 6;
    var cyc = new Cyclotomy();
    Console.WriteLine("the lattice our angles are forced onto (adopted 2026-08-03 from NivenRationalityRootClaim)");
    Console.WriteLine("  OWN       path k/(2(N+1)); physical ring k/N only for N>=3. Our graph, our boundary");
    Console.WriteLine("            condition. The path-rate row is not a third family: rates carry sin^2(theta),");
    Console.WriteLine("            and sin^2 = (1 - cos 2theta)/2, so they sit on the DOUBLED path angle k/(N+1).");
    Console.WriteLine("  INHERITED which of them have a rational 2*cos (Niven: order in {1,2,3,4,6}) and what degree");
    Console.WriteLine("            the rest carry ([Q(2cos):Q] = phi(order)/2). True of every cos(q*pi), q rational.");
    Console.WriteLine("  Inherited is EMPTY on the object on purpose: a predicate over a range is not an output of");
    Console.WriteLine("  anything of ours, so nothing is upstream of it. That gap is the finding, not a stub.");
    Console.WriteLine();
    Console.WriteLine($"  {"N",3}  {"family",-10} {"orders (degree, * = rational 2cos)",-46} {"all rational",12} {"max deg",7}");
    for (int n = 2; n <= cnMax; n++)
    {
        var families = new List<(string Label, IReadOnlyList<int> Orders)>
        {
            ("path", Cyclotomy.PathOrders(n)),
            ("path rates", Cyclotomy.PathRateOrders(n)),
        };
        if (n >= 3) families.Add(("ring", Cyclotomy.RingOrders(n)));
        foreach (var (label, orders) in families)
        {
            string cells = string.Join(" ", orders.Select(o =>
                $"{o}({Cyclotomy.Degree(o)}){(Cyclotomy.IsRational(o) ? "*" : "")}"));
            string all = Cyclotomy.AllRational(orders) ? "yes" : "no";
            Console.WriteLine($"  {n,3}  {label,-10} {cells,-46} {all,12} {Cyclotomy.MaxDegree(orders),7}");
        }
        if (n == 2) Console.WriteLine("       ring omitted: the two-site ring has one bond, outside the k/N cycle spectrum");
        Console.WriteLine();
    }
    if (cnMax >= 4)
    {
        Console.WriteLine("  read the N=4 rows: ring all rational, path rates not. The angles live on the same object and");
        Console.WriteLine("  the arithmetic separates them, so 'the values are irrational' is the wrong sentence to carry");
        Console.WriteLine("  around -- it is inherited and true of almost everything. The sentence worth having is that we");
        Console.WriteLine("  built something whose spectrum is FORCED onto a cyclotomic lattice, and that one IS ours.");
        Console.WriteLine();
    }
    Console.WriteLine($"  Own = [{string.Join("; ", cyc.Own)}]");
    Console.WriteLine($"  Inherited = [{string.Join("; ", cyc.Inherited)}]  (empty, see above)");
    return;
}

// ---- run mode "divisor": the value the Hamiltonian cannot move ----
// Mirror gave the between-block folds, Seed the within-block self-duality. This is the third thing the
// same mirror leaves behind: on the R90 locus the corner block carries lambda = -4*gbar with
// multiplicity at least floor(N/2) for EVERY coupling, and at least N on the locus's zero-mean
// stratum, where the diagonal cells pay into the count instead of charging it. The point of running it
// here is the ontology: the object
// is the first in this world that hangs on ANOTHER object, because the room shortage that does the
// freezing is the mirror's fixed-room count, not the divisor's. Adopted 2026-07-25 (registry F140).
if (args.Length > 0 && args[0] == "divisor")
{
    int dnMax = args.Length > 1 ? int.Parse(args[1]) : 7;
    const long dj = 90, dden = 100;      // J = 0.9, rates in hundredths: exact integers
    var dworld = new World();

    Console.WriteLine("the frozen divisor: a value the Hamiltonian cannot move (adopted 2026-07-25, F140)");
    Console.WriteLine("  source docs/proofs/PROOF_R90_FROZEN_DIVISOR.md");
    Console.WriteLine("  On the R90 locus (every reflection pair of rates carrying the same total) the corner block");
    Console.WriteLine("  holds lambda = -4*gbar at EVERY coupling. Not a symmetry, not a conserved quantity: a shortage.");
    Console.WriteLine();
    Console.WriteLine("  THE ROOMS (pure counting, no matrix). The cell mirror tauQ fixes exactly the cells (a, R(a)):");
    Console.WriteLine("  the coherence between a site and its own mirror partner, one per site. An involution's even");
    Console.WriteLine("  rooms outnumber its odd rooms by exactly its fixed count, and an ODD operator must send the");
    Console.WriteLine("  bigger half into the smaller. What will not fit freezes.");
    Console.WriteLine();
    Console.WriteLine($"  {"N",3} {"fixed",6} {"dim O+",7} {"dim O-",7} {"surplus",8} {"tax",4} {"frozen",7} {"GFub",5}  {"odd? hop / rate",22}");
    for (int n = 3; n <= dnMax; n++)
    {
        var mir = new Mirror(dworld, n, dj, 0.5);
        var g = Divisor.Locus(n, 9, 2, -3, 5);
        var div = new Divisor(mir, n, dj, g, dden);
        var (fx, dp, dm, sur, tax, fr) = div.Rooms();
        var (hop, rate) = div.OddnessResidual();
        int rk = div.KernelDimensionUpperBound();
        string rks = rk.ToString();
        Console.WriteLine($"  {n,3} {fx,6} {dp,7} {dm,7} {sur,8} {tax,4} {fr,7} {rks,5}  {hop,10:E1} / {rate,9:E1}");
    }
    Console.WriteLine();
    Console.WriteLine("  surplus = fixed: the shortage IS the mirror's fixed-cell count on the COHERENCES. (Its");
    Console.WriteLine("  trace over the whole block counts the diagonal cells too and is N, which is the number");
    Console.WriteLine("  the zero-mean column below reads.) tax = dim D-, the diagonal cells' mirror pairs, which");
    Console.WriteLine("  are EVEN under the mirror rather than odd, and eat half: frozen = surplus - tax =");
    Console.WriteLine("  floor(N/2), one per balanced pair. The identity holds on both strata, but tax = dim D-");
    Console.WriteLine("  does not: below, the diagonal cells pay rather than charge, so the tax is -1 at odd N");
    Console.WriteLine("  (the centre cell's own room) and 0 at even N, where there is no centre cell to pay it.");
    Console.WriteLine("  GFub = two-prime upper bound on rational dim ker(L_block + 4*gbar); equality with the");
    Console.WriteLine("  proved frozen lower bound certifies the exact count at that input, never a spectrum.");
    Console.WriteLine("  The two residuals are the hypothesis checked cell by cell: the hop part is odd always, the rate");
    Console.WriteLine("  part is odd EXACTLY on the locus. Step off the locus and the second one is what breaks.");

    Console.WriteLine();
    Console.WriteLine("  THE ZERO-MEAN STRATUM. The tax is charged by the diagonal cells, and it is charged because");
    Console.WriteLine("  their recentered value is the constant -4*gbar: even under the mirror where everything else");
    Console.WriteLine("  is odd. Set gbar = 0, which this locus permits as soon as the rates may change sign, and");
    Console.WriteLine("  there is nothing there to be even. The whole block is odd, nothing is taken out of the");
    Console.WriteLine("  surplus, and at odd N the centre cell puts one room back in, so the proved minimum is N:");
    Console.WriteLine("  one mode per SITE. Geometric equality is checked at selected nonzero J for N=3..7.");
    Console.WriteLine();
    Console.WriteLine($"  {"",3} {"--- gbar = 0.09 ---",-19}  {"--- gbar = 0 ------",-19}");
    Console.WriteLine($"  {"N",3} {"tax",4} {"frozen",7} {"GFub",5}  {"tax",4} {"frozen",7} {"GFub",5}  " +
                      $"{"whole-block odd?"}");
    for (int n = 3; n <= Math.Min(dnMax, 8); n++)
    {
        var mz = new Mirror(dworld, n, 1.0, 0.5);
        var paid = new Divisor(mz, n, dj, Divisor.Locus(n, 9, 2, -3, 5), dden);
        var free = new Divisor(mz, n, dj, Divisor.Locus(n, 0, 2, -3, 5), dden);
        var (_, _, _, _, txP, frP) = paid.Rooms();
        var (_, _, _, _, txF, frF) = free.Rooms();
        Console.WriteLine($"  {n,3} {txP,4} {frP,7} {paid.KernelDimensionUpperBound(),5}  " +
                          $"{txF,4} {frF,7} {free.KernelDimensionUpperBound(),5}  " +
                          $"{paid.WholeBlockOddnessResidual(),9:E1} vs {free.WholeBlockOddnessResidual(),9:E1}");
    }
    Console.WriteLine();
    Console.WriteLine("  The last column is the discriminator, and it is the mechanism itself: tauQ M~ tauQ + M~ over");
    Console.WriteLine("  the WHOLE block, diagonal cells included. On the left it is 8*gbar, and that defect is");
    Console.WriteLine("  what CREATES the tax; on the right it is machine zero, so nothing is charged. (The usual");
    Console.WriteLine("  rate residual cannot see this: it skips the diagonal cells, which is exactly where the");
    Console.WriteLine("  two strata differ.)");
    Console.WriteLine("  Negative site rates are the price of the right-hand column, except at its one degenerate");
    Console.WriteLine("  point gamma == 0, so it is arithmetic and not a dissipating channel.");

    int shown = dnMax;
    var mw = new Mirror(dworld, shown, 1.0, 0.5);
    var dv = new Divisor(mw, shown, dj, Divisor.Locus(shown, 9, 2, -3, 5), dden);
    Console.WriteLine();
    Console.WriteLine($"  N={shown}: root = -4*gbar = {dv.Root:0.0000}, its GammaFold partner 4*gbar - 2*sigma = {dv.FoldRoot:0.0000}");
    Console.WriteLine("  the four corners, the root picked by how many one-sided folds separate the block from (1,1):");
    foreach (var (p, q, folds, root) in dv.Corners())
        Console.WriteLine($"    block ({p},{q})  folds={folds}  root {root,8:0.0000}   {(folds % 2 == 0 ? "-4*gbar" : "4*gbar-2*sigma")}");
    Console.WriteLine("  the fold parity is what this object owns, and it travels: it holds on both chains.");
    Console.WriteLine("  that no OTHER block carries is a Heisenberg statement on a non-uniform profile (what confines the divisor is");
    Console.WriteLine("  ZZ as a QUARTIC term, not the diagonal it puts on h); this world runs the XY chain,");
    Console.WriteLine("  where the same root spreads. Not adopted here.");

    var (dist, per, total) = dv.Ladder();
    Console.WriteLine();
    Console.WriteLine("  the ladder: a frozen mode cannot move until the coupling has walked the excitation from one");
    Console.WriteLine("  site of its pair to the other, so distance buys immunity and the ends of the chain hold longest:");
    for (int i = 0; i < dist.Length; i++)
        Console.WriteLine($"    pair {i + 1,2} at sites ({i + 1}, {shown - i}): distance {dist[i],2}  order at least J^{per[i]}");
    Console.WriteLine($"    total valuation at least 2*floor(N^2/4) = {total};  boundary clock modulus {dv.ClockModulus}");
    Console.WriteLine("    Sharpness was exact-checked at N=3..8; the all-N nonvanishing remains open.");

    // past the wall: the spectrum died at N=8, but the corner block is N^2, not 4^N. The divisor
    // walks straight on, and the room count needs no matrix at all.
    Console.WriteLine();
    Console.WriteLine("  PAST THE WALL. The spectrum died at N=8; the corner block is N^2, so the divisor does not");
    Console.WriteLine("  notice. Rooms are pure counting; GFub is one modular elimination on an N^2 x N^2 block:");
    Console.WriteLine($"  {"N",4} {"cells",7} {"fixed",6} {"frozen",7} {"GFub",5} {"exact?",6}   {"odd? rate",10}");
    foreach (int n in new[] { 8, 9, 10, 12, 14, 16, 20 })
    {
        var mm = new Mirror(dworld, n, 1.0, 0.5);
        var dd = new Divisor(mm, n, dj, Divisor.Locus(n, 9, 2, -3, 5), dden);
        var (fx2, _, _, _, _, fr2) = dd.Rooms();
        var (_, rate2) = dd.OddnessResidual();
        int rk2 = dd.KernelDimensionUpperBound();
        Console.WriteLine($"  {n,4} {n * n,7} {fx2,6} {fr2,7} {rk2,5} {(rk2 == fr2 ? "yes" : "open"),6}   {rate2,10:E1}");
    }

    Console.WriteLine();
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. Its parent is the MIRROR, not the frame (Marginal reached a non-frame");
    Console.WriteLine("  parent first, on the running cloud it reads; this is the first among the closed-form objects):");
    Console.WriteLine($"    own       (left) : {string.Join(", ", dv.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", dv.Inherited)}");
    Console.WriteLine("  The divisor owns the frozen count, the root and the ladder. It owns NEITHER the surplus NOR the");
    Console.WriteLine("  tax -- both are tauQ fixed-counts, so both are the mirror's; what is the divisor's is only the");
    Console.WriteLine("  SUBTRACTION and what sits in the result. A catalog cannot hold a");
    Console.WriteLine("  way, only what the way leaves behind; here it turns out the divisor cannot hold its own reason.");
    return;
}

// ---- run mode "atmosphere": the mirror's price when the watchings co-vary ----
if (args.Length > 1 && args[0] == "atmosphere" && args[1] == "gallery")
{
    // the data behind the two gallery images (visualizations/README.md, "The Atmosphere"), read off the object:
    // the block prices K_p + K_q (each block's centre is -(K_p + K_q)/2) and the cell rates and dark classes of
    // six weathers each, at N = 6
    if (args.Length < 3)
    {
        Console.Error.WriteLine("atmosphere gallery <out.json>");
        Environment.ExitCode = 2;
        return;
    }
    const int agN = 6;
    var agWorld = new World();
    long[,] AgRing(long kappa)
    {
        var m = new long[agN, agN];
        for (int k = 0; k < agN; k++) m[k, (k + 1) % agN] = m[(k + 1) % agN, k] = kappa;
        return m;
    }
    long[,] AgStar(long kappa)
    {
        var m = new long[agN, agN];
        for (int l = 1; l < agN; l++) m[0, l] = m[l, 0] = kappa;
        return m;
    }
    long[,] AgPairs(long kappa)
    {
        var m = new long[agN, agN];
        for (int k = 0; k + 1 < agN; k += 2) m[k, k + 1] = m[k + 1, k] = kappa;
        return m;
    }
    long[,] AgTriangles(long kappa)
    {
        var m = new long[agN, agN];
        foreach (int b in new[] { 0, 3 })
            for (int k = b; k < b + 3; k++)
                for (int l = k + 1; l < b + 3; l++) m[k, l] = m[l, k] = kappa;
        return m;
    }
    long[,] AgSeeded()                      // the run mode's integer pattern: seed 7, every covariance in {-3..3} \ {0}
    {
        var rng = new Random(7);
        var m = new long[agN, agN];
        for (int k = 0; k < agN; k++)
            for (int l = k + 1; l < agN; l++)
            {
                long v = 0;
                while (v == 0) v = rng.Next(-3, 4);
                m[k, l] = m[l, k] = v;
            }
        return m;
    }
    long[][] AgRows(long[,] m) => Enumerable.Range(0, agN).Select(k => Enumerable.Range(0, agN).Select(l => m[k, l]).ToArray()).ToArray();
    object AgBowl(string name, long gamma, long[,] cov)
    {
        var at = new Atmosphere(new Mirror(agWorld, agN, 1.0, gamma), cov);
        var ok = at.QualifyingPopcounts();
        var prices = new List<long[]>();
        foreach (int p in ok)
            foreach (int q in ok) prices.Add(new long[] { p, q, at.BlockPrice(p, q) });
        return new { name, N = agN, gamma, covariance = AgRows(cov), qualifying = ok, prices };
    }
    object AgCells(string name, long gamma, long[,] cov)
    {
        var at = new Atmosphere(new Mirror(agWorld, agN, 1.0, gamma), cov);
        int d = 1 << agN;
        var rates = Enumerable.Range(0, d).Select(i => Enumerable.Range(0, d).Select(j => at.Rate(i, j)).ToArray()).ToArray();
        return new { name, N = agN, gamma, covariance = AgRows(cov), dark = at.DarkCount(), rates, classes = at.DarkClasses() };
    }
    var agDoc = new
    {
        source = "dotnet run --project compute/MirrorWorld -- atmosphere gallery <out.json> (MirrorWorld's Atmosphere)",
        bowl = new object[]
        {
            AgBowl("anti-correlated end", 10, Atmosphere.Uniform(agN, -2)),
            AgBowl("featureless", 10, new long[agN, agN]),
            AgBowl("shared field", 10, Atmosphere.Uniform(agN, 3)),
            AgBowl("integer pattern", 10, AgSeeded()),
            AgBowl("ring", 10, AgRing(3)),
            AgBowl("star", 10, AgStar(3)),
        },
        cells = new object[]
        {
            AgCells("anti-correlated end", 10, Atmosphere.Uniform(agN, -2)),
            AgCells("featureless", 10, new long[agN, agN]),
            AgCells("full correlation", 10, Atmosphere.Uniform(agN, 10)),
            AgCells("three anti-correlated pairs", 1, AgPairs(-1)),
            AgCells("ring, positive covariance", 2, AgRing(1)),
            AgCells("two triangles, positive covariance", 2, AgTriangles(1)),
        },
    };
    File.WriteAllText(args[2], System.Text.Json.JsonSerializer.Serialize(agDoc));
    Console.WriteLine($"the atmosphere gallery data: {args[2]}");
    return;
}

if (args.Length > 0 && args[0] == "atmosphere")
{
    int atN = args.Length > 1 ? int.Parse(args[1]) : 4;
    if (atN < 2 || atN > 6)
    {
        Console.Error.WriteLine("atmosphere N: 2 <= N <= 6");
        Environment.ExitCode = 2;
        return;
    }
    var atWorld = new World();
    var atRng = new Random(7);
    var atPattern = new long[atN, atN];
    for (int atK = 0; atK < atN; atK++)
        for (int atL = atK + 1; atL < atN; atL++)
        {
            long atV = 0;
            while (atV == 0) atV = atRng.Next(-3, 4);
            atPattern[atK, atL] = atPattern[atL, atK] = atV;
        }
    long atBinom = 1;
    for (int atI = 1; atI <= atN; atI++) atBinom = atBinom * (atN + atI) / atI;     // C(2N, N)
    long atCells = 1L << atN;
    var atRing = new long[atN, atN];
    var atStar = new long[atN, atN];
    for (int atK = 0; atK < atN; atK++)
    {
        atRing[atK, (atK + 1) % atN] = atRing[(atK + 1) % atN, atK] = 3;
        if (atK > 0) atStar[0, atK] = atStar[atK, 0] = 3;
    }
    var atWeathers = new (string Name, long Gamma, long[,] Cov, long? Dark)[]
    {
        ("featureless (gamma_0)", 10, new long[atN, atN], atCells),
        ("shared, kappa = 3", 10, Atmosphere.Uniform(atN, 3), atCells),
        ("ring, kappa = 3", 10, atRing, atCells),
        ("star, kappa = 3", 10, atStar, atCells),
        ("integer pattern (seed 7)", 10, atPattern, null),
        ("full correlation", 10, Atmosphere.Uniform(atN, 10), atBinom),
        ("anti-correlated end", atN - 1, Atmosphere.Uniform(atN, -1), atCells + 2),
    };

    Console.WriteLine("the atmosphere: the mirror's price when the watchings co-vary (adopted 2026-10-11)");
    Console.WriteLine("  source experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md (typed: CorrelatedZDephasingPriceClaim)");
    Console.WriteLine("  The Mirror pays its fold one number, 2*N*gamma. Let the sites' Z watchings co-vary, a = gamma*I + C,");
    Console.WriteLine("  and the fold pays each cell its Ising energy K(ket) + K(bra) instead; the table reads whether the legs hold.");
    Console.WriteLine();
    Console.WriteLine($"  N = {atN}, open XY chain, J = 1");
    Console.WriteLine($"  {"weather",-26} {"gamma",5} {"folds",6} {"free",6} {"footprint",10} {"closed",10} {"one-K popcounts",16} {"centres",7} {"mean",5} {"dark",5} {"adopted",7}");
    bool atLegs = true, atCentres = true, atMean = true, atDark = true, atLaw = true;
    foreach (var atW in atWeathers)
    {
        var atAtm = new Atmosphere(new Mirror(atWorld, atN, 1.0, atW.Gamma), atW.Cov);
        double atFolds = 0, atFree = 0, atCentre = 0;
        var atQual = atAtm.QualifyingPopcounts();
        atLaw &= atQual.SequenceEqual(atAtm.QualifyingPopcountsByLaw());
        for (int atP = 0; atP <= atN; atP++)
            for (int atQ = 0; atQ <= atN; atQ++)
            {
                atFolds = Math.Max(atFolds, Math.Max(atAtm.BraFoldResidual(atP, atQ), atAtm.KetFoldResidual(atP, atQ)));
                atFree = Math.Max(atFree, Math.Max(atAtm.TransposeResidual(atP, atQ), atAtm.KleinResidual(atP, atQ)));
                if (Array.IndexOf(atQual, atP) >= 0 && Array.IndexOf(atQual, atQ) >= 0)
                    atCentre = Math.Max(atCentre, atAtm.BraFoldResidualAtScalarPrice(atP, atQ, atAtm.BlockPrice(atP, atQ)));
            }
        long atFoot = atAtm.FootprintByCells(), atClosed = atAtm.FootprintClosedForm();
        bool atMeanOk = atAtm.IsingSum() == atCells * atN * atW.Gamma;
        int atDarkCount = atAtm.DarkCount();
        atLegs &= atFolds == 0.0 && atFree == 0.0 && atFoot == atClosed;
        atCentres &= atCentre == 0.0;
        atMean &= atMeanOk;
        if (atW.Dark is long atExpect) atDark &= atDarkCount == atExpect;
        string atQualText = "{" + string.Join(",", atQual) + "}";
        string atExpectText = atW.Dark is long atE ? atE.ToString() : "-";
        Console.WriteLine($"  {atW.Name,-26} {atW.Gamma,5} {atFolds,6:G3} {atFree,6:G3} {atFoot,10} {atClosed,10} {atQualText,16} {atCentre,7:G3} {(atMeanOk ? "yes" : "NO"),5} {atDarkCount,5} {atExpectText,7}");
    }
    Console.WriteLine();
    Console.WriteLine("  folds / free: the worst entry-wise residual of the two fold legs at the cell price, and of the");
    Console.WriteLine("  transpose and Klein legs. footprint: the residual the mirror no longer cancels, summed cell by cell,");
    Console.WriteLine("  beside its closed form 8*4^N*sum_{k<l} C_kl^2. one-K popcounts: where the Ising energy is one number;");
    Console.WriteLine("  centres: the worst bra-fold residual of the blocks with both popcounts there, at the one price K_p + K_q");
    Console.WriteLine("  (each such block and its image pair about -(K_p + K_q)/2).");
    Console.WriteLine("  mean: K averages to N*gamma. dark: the cells of rate zero, beside the adopted count where one is adopted");
    Console.WriteLine("  (2^N, C(2N,N) at full correlation, 2^N + 2 at the anti-correlated end, gamma = N - 1, kappa = -1).");
    Console.WriteLine($"  every leg exact and the footprint met: {(atLegs ? "yes" : "NO")}; the qualifying blocks fold at one number: {(atCentres ? "yes" : "NO")};");
    Console.WriteLine($"  the Mirror's price is the mean: {(atMean ? "yes" : "NO")}; the dark counts meet their adopted forms: {(atDark ? "yes" : "NO")};");
    Console.WriteLine($"  the one-K popcounts are the four-shapes law's, read from the covariances alone: {(atLaw ? "yes" : "NO")}.");
    Console.WriteLine();
    Console.WriteLine("  THE DARK CLASSES: the configurations the noise cannot tell apart (site 0 first, classes of one");
    Console.WriteLine("  configuration left out); for a positive semidefinite a the dark cells are the cells inside them, the");
    Console.WriteLine("  sum of their squared sizes. Dark to the noise, not thereby to the chain (AtmosphereTests pins the");
    Console.WriteLine("  open XY chain carrying the Neel cells of a positive ring out of the dark cells and leaving the GHZ");
    Console.WriteLine("  cells unmoved).");
    foreach (var atW in atWeathers)
    {
        var atAtm = new Atmosphere(new Mirror(atWorld, atN, 1.0, atW.Gamma), atW.Cov);
        var atClasses = atAtm.DarkClasses();
        long atSquares = atClasses.Sum(cl => (long)cl.Length * cl.Length);
        var atBig = atClasses.Where(cl => cl.Length > 1).ToList();
        string AtBits(int i) => new string(Enumerable.Range(0, atN).Select(k => ((i >> k) & 1) == 1 ? '1' : '0').ToArray());
        string atText = atBig.Count == 0 ? "none"
            : atBig.Count <= 2 && atBig.All(cl => cl.Length <= 4)
                ? string.Join("  ", atBig.Select(cl => "{" + string.Join(" ", cl.Select(AtBits)) + "}"))
                : "sizes " + string.Join(" ", atBig.Select(cl => cl.Length));
        Console.WriteLine($"    {atW.Name,-26} {atText}   (sum of squares {atSquares}, dark {atAtm.DarkCount()})");
    }
    Console.WriteLine();
    var atLast = new Atmosphere(new Mirror(atWorld, atN, 1.0, 10), Atmosphere.Uniform(atN, 3));
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. Its parent is the MIRROR: what changes is the mirror's price, so the leg maps,");
    Console.WriteLine("  the orbit and the price as a mean stay the mirror's, and the variance with them (every site at the");
    Console.WriteLine("  Mirror's gamma). The atmosphere owns the covariance-dressed rate and price and what follows from them:");
    Console.WriteLine($"    own       (left) : {string.Join(", ", atLast.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", atLast.Inherited)}");
    Console.WriteLine($"  The inherited price stays true in every weather as the mean ({(atMean ? "read above" : "FAILED above")}).");
    return;
}

// ---- run mode "blind": the blind seat -- what a one-seat watching cannot touch ----
if (args.Length > 0 && args[0] == "blind")
{
    int bn = args.Length > 1 ? int.Parse(args[1]) : 11;
    var bworld = new World();

    Console.WriteLine("the blind seat: put the watching on ONE seat and count what it cannot touch (adopted 2026-08-24)");
    Console.WriteLine("  source experiments/seats/THE_SEAT_THAT_CUTS.md + experiments/seats/THE_BLIND_SITE.md (F157)");
    Console.WriteLine("  blind(seat) = N - rank of the seat's Krylov matrix, read exactly at two GF(p) primes;");
    Console.WriteLine("  this bounds rational blindness from above and can be strict if both primes are bad.");
    Console.WriteLine("  No eigensolver; on the UNIFORM chain the rational law closes to integers, one per book.");
    Console.WriteLine("  The ZZ form is fine-tuned to a LOCUS: under an anisotropy on the ZZ term the");
    Console.WriteLine("  mirror-forced centre seat keeps its blindness provably (its two halves are reflection-");
    Console.WriteLine("  conjugate, so they share every root), while every other seat the law names is blind only");
    Console.WriteLine("  on a zero set -- at N = 9 seat 1 that is Delta = 0, +-1 and +-sqrt(3), and nothing else.");
    Console.WriteLine("  ker L_SE(seat) is 1 + blind on the zero-free chain, and in general 1 + dim commutant of H");
    Console.WriteLine("  on the seat's KRYLOV COMPLEMENT: equal exactly when that restriction is simple.");
    Console.WriteLine("  One fence: where the seat's own ray is H-invariant (an isolated seat) that ray is dark");
    Console.WriteLine("  too, and the dark states are a UNION of two subspaces, which no single count reports.");
    Console.WriteLine();
    Console.WriteLine("  uniform chain, both books, every seat: count | closed form (they must agree)");
    foreach (bool book in new[] { true, false })
    {
        var bs = new BlindSeat(bworld, bn, Enumerable.Repeat(1L, bn - 1).ToArray(), heisenberg: book);
        var counts = Enumerable.Range(0, bn).Select(s => bs.Blind(s)).ToArray();
        var laws = Enumerable.Range(0, bn).Select(s => bs.UniformLaw(s)).ToArray();
        Console.WriteLine($"  {(book ? "ZZ on " : "ZZ off"),-7} count [{string.Join(" ", counts)}]");
        Console.WriteLine($"          law   [{string.Join(" ", laws)}]  match: {counts.SequenceEqual(laws)}");
    }
    Console.WriteLine();
    Console.WriteLine("  the parity forcing (XY book): at an odd seat of an odd chain both leftover blocks have odd");
    Console.WriteLine("  size, a zero-diagonal Jacobi block of odd size is singular, so the seat is blind at EVERY");
    Console.WriteLine("  zero-free profile. An irregular signed profile, both books:");
    var irr = new long[] { 2, -5, 7, 3, -1, 4, 6, -2, 5, 1, -3, 2, 7, -4 };
    var bonds = Enumerable.Range(0, bn - 1).Select(i => irr[i % irr.Length]).ToArray();
    foreach (bool book in new[] { true, false })
    {
        var bs = new BlindSeat(bworld, bn, bonds, heisenberg: book);
        var counts = Enumerable.Range(0, bn).Select(s => bs.Blind(s)).ToArray();
        Console.WriteLine($"  {(book ? "ZZ on " : "ZZ off"),-7} [{string.Join(" ", counts)}]"
            + (book ? "" : "   (odd seats forced when N is odd)"));
    }
    Console.WriteLine();
    Console.WriteLine("  the span against the count on the uniform chain (zero-free, so span = 1 + blind):");
    {
        var bs = new BlindSeat(bworld, bn, Enumerable.Repeat(1L, bn - 1).ToArray(), heisenberg: true);
        var pairs = Enumerable.Range(0, bn).Select(s => $"{s}:{bs.Span(s)}|{1 + bs.Blind(s)}");
        Console.WriteLine($"  seat:span|1+blind  {string.Join("  ", pairs)}");
    }
    Console.WriteLine();
    Console.WriteLine("  past the wall (the count is an N x N integer rank; the laws walk with it):");
    foreach (int n in new[] { 60, 120, 200 })
    {
        int bad = 0;
        foreach (bool book in new[] { true, false })
        {
            var bs = new BlindSeat(bworld, n, Enumerable.Repeat(1L, n - 1).ToArray(), heisenberg: book);
            for (int s = 0; s < n; s++) if (bs.Blind(s) != bs.UniformLaw(s)) bad++;
        }
        Console.WriteLine($"  N = {n,3}: mismatches over both books, every seat: {bad}");
    }
    Console.WriteLine();
    Console.WriteLine("  on a graph given by its bonds: the triangle with one dephased seat d = 0, couplings (J_du, J_dv, J_uv),");
    Console.WriteLine("  blind(d) in both books, the Heisenberg one against the Krylov determinant's factor (J_du - J_dv)*e2,");
    Console.WriteLine("  e2 = J_du*J_dv + J_du*J_uv + J_dv*J_uv (PROOF_ONE_DEPHASED_SEAT):");
    foreach (var (du, dv, uv) in new (long, long, long)[] { (3, 6, -2), (2, 2, 3), (2, 2, -1), (1, 2, 3), (1, 2, 0) })
    {
        var tri = new (int, int, long)[] { (0, 1, du), (0, 2, dv), (1, 2, uv) };
        long e2 = du * dv + du * uv + dv * uv;
        int zzBlind = new BlindSeat(bworld, 3, tri, heisenberg: true).Blind(0);
        int xyBlind = new BlindSeat(bworld, 3, tri, heisenberg: false).Blind(0);
        Console.WriteLine($"  ({du,2}, {dv,2}, {uv,2}): ZZ on blind {zzBlind} (factor {(du - dv) * e2}), ZZ off blind {xyBlind}");
    }
    return;
}

// ---- run mode "greyroom": the grey room -- where the light is one number on a room the Hamiltonian keeps ----
if (args.Length > 0 && args[0] == "greyroom")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 5;
    bool gring = args.Length > 2 && args[2] == "ring";
    var gworld = new World();
    var gr = new GreyRoom(gworld, gn, Enumerable.Repeat(1L, gring ? gn : gn - 1).ToArray(), ring: gring);

    Console.WriteLine("the grey room: under equal light the dissipator is one number on each Hamming plane of a block,");
    Console.WriteLine("  and a room the Hamiltonian keeps inside one plane lets the motion through whole, e^{tL} = e^{mu t} e^{tL_H}");
    Console.WriteLine("  (adopted 2026-11-06 from docs/THE_GREY_GLASS.md, docs/proofs/PROOF_GREY_GLASS_LADDER_IMAGES.md, F171)");
    Console.WriteLine("  room = dim(block) - rank of the Krylov rows the cells off the plane generate under ad_H, exact at two GF(p) primes:");
    Console.WriteLine("  an UPPER bound on the rational room; the LOWER bound is the ladders' theorem, C(N, k) where the");
    Console.WriteLine("  image of the boundary block (k, 0) is kept (always on the chain; on the ring by the parity rules);");
    Console.WriteLine("  where the two meet the room is certified. No eigensolver, and gamma never enters.");
    Console.WriteLine($"  uniform XY {(gring ? "ring" : "open chain")}, N = {gn}; blocks (p, q) with p >= q, every height of the window:");
    Console.WriteLine("  (p,q)  k   room  ladder  kept  products  certified");
    for (int p = 0; p <= gn; p++)
        for (int q = 0; q <= p; q++)
            foreach (int k in gr.Window(p, q))
            {
                int room = gr.Room(p, q, k), ladder = gr.LadderBound(p, q, k);
                Console.WriteLine($"  ({p},{q})  {k}   {room,4}  {ladder,6}  {(gr.Kept(p, q, k) ? "yes" : "no "),4}  {gr.Products(p, q, k),8}  {(room == ladder ? "yes" : "no")}");
            }
    Console.WriteLine();
    Console.WriteLine("  the block (1, 1) on the other book (Heisenberg, ZZ on): the frozen modes of the uniform point");
    var gh = new GreyRoom(gworld, gn, Enumerable.Repeat(1L, gring ? gn : gn - 1).ToArray(), ring: gring, heisenberg: true);
    Console.WriteLine($"  room at height 2: {gh.Room(1, 1, 2)}   (open chain: floor(N/2); ring: the XY ring's)");
    return;
}

// ---- run mode "doubleslit": the phenomenon composed from the atoms (the access layer) ----
// DoubleSlit IS Field at N=1: two places |L>,|R>, the humps = the immortal diagonal, the fringe = the
// between |L><R| (the k=1 coherence) paying -2gamma. Nothing new is computed; the atoms are assembled
// under the name so the phenomenon is recognizable where Pair + Field alone were not. The MEANING lives
// in docs/quantum/DOUBLE_SLIT_TRANSLATED.md.
if (args.Length > 0 && args[0] == "doubleslit")
{
    const double dsg = 0.05, dsdt = 0.05;   // gamma = 0.05: the code convention gamma_0 (a round number standing in for the hardware's ~5e3 Hz)
    var dsworld = new World();
    var ds = new DoubleSlit(dsworld, dsg);
    double fringe0 = ds.Fringe;
    Console.WriteLine("the double slit, composed from the atoms: Field at N=1 (Pair + Field, nothing new)");
    Console.WriteLine("  two places |L>,|R>: the humps are the immortal diagonal; the fringe is the between |L><R|,");
    Console.WriteLine($"  the k=1 coherence, rate {ds.BetweenRate:0.00} = -2*gamma -- the generator of |rho_LR(t)| = e^(-2*gamma*t).");
    Console.WriteLine("  the watching never touches the humps; it carves the between away. Meaning: DOUBLE_SLIT_TRANSLATED.md");
    Console.WriteLine();
    Console.WriteLine($"  gamma = {dsg} (the code convention gamma_0, a round number in the hardware's range); the coherence 1/e time is 1/(2*gamma) = 10");
    Console.WriteLine($"  {"t",5} {"humps",8} {"fringe",8} {"fringe/f0",10} {"e^(-2gt)",9}");
    for (int s = 0; s <= 600; s++)
    {
        if (s % 120 == 0)
            Console.WriteLine($"  {ds.T,5:0.00} {ds.Humps,8:0.000} {ds.Fringe,8:0.000} {ds.Fringe / fringe0,10:0.000} {Math.Exp(ds.BetweenRate * ds.T),9:0.000}");
        ds.Watch(dsdt);
    }
    Console.WriteLine();
    Console.WriteLine("  the humps stay flat (the particle face, never watched away); the fringe fades on the exp");
    Console.WriteLine("  law (the wave face, the between paying -2gamma), stepped here by the world's forward Euler at");
    Console.WriteLine("  dt = 0.05 beside the exact column. The pattern is what not being watched looks like.");
    return;
}

// ---- run mode "cat": Schrodinger's cat composed as Field at N (the k=N sighting) ----
// The two definite branches (dead |0..0>, alive |1..1>) are the immortal diagonal; the coherence between
// them (k=N) pays -2*gamma*N and dies N times faster than the slit's k=1 -- the same law, the far end.
// The dynamics needs Field's 4^N, so keep N small; the N-scaling law (why a real cat never superposes) is
// pure arithmetic. Meaning in docs/quantum/SCHRODINGERS_CAT_TRANSLATED.md.
if (args.Length > 0 && args[0] == "cat")
{
    int catN = args.Length > 1 ? int.Parse(args[1]) : 4;
    const double catg = 0.05, catdt = 0.05;
    var catworld = new World();
    if (catN <= 12)                                        // the dynamics builds Field's 4^N; keep it small
    {
        var cat = new Cat(catworld, catN, catg);
        double coh0 = cat.CatCoherence;
        double tau = 1.0 / (2.0 * catg * catN);
        Console.WriteLine($"Schrodinger's cat, composed as Field at N={catN} (the k=N sighting, nothing new)");
        Console.WriteLine("  two definite branches |0..0> (dead), |1..1> (alive): the immortal diagonal, the poles that stay;");
        Console.WriteLine($"  the coherence |0..0><1..1> between them is the 'both at once', disagreement k={catN}, rate {cat.CoherenceRate:0.00}");
        Console.WriteLine($"  = -2*gamma*N. Its 1/e time is 1/(2*gamma*N) = {tau:0.0} -- it dies {catN}x faster than the slit's k=1.");
        Console.WriteLine("  Meaning: SCHRODINGERS_CAT_TRANSLATED.md");
        Console.WriteLine();
        Console.WriteLine($"  gamma = {catg}");
        Console.WriteLine($"  {"t",6} {"branches",9} {"cat-coh",8} {"coh/c0",8} {"e^(-2Ngt)",10}");
        int steps = (int)Math.Round(5 * tau / catdt);      // run to ~5 lifetimes
        int every = Math.Max(1, steps / 5);
        for (int s = 0; s <= steps; s++)
        {
            if (s % every == 0)
                Console.WriteLine($"  {cat.T,6:0.00} {cat.Branches,9:0.000} {cat.CatCoherence,8:0.000} {cat.CatCoherence / coh0,8:0.000} {Math.Exp(cat.CoherenceRate * cat.T),10:0.000}");
            cat.Watch(catdt);
        }
        Console.WriteLine();
        Console.WriteLine("  the branches stay flat (the definite poles are immortal); the 'both at once' vanishes fast.");
    }
    else
    {
        Console.WriteLine($"Schrodinger's cat at N={catN}: the dynamics builds Field's 4^N (too big past N=12), so");
        Console.WriteLine("  the run shows the N-scaling law only -- it is pure arithmetic and holds for any N (a real cat's own N).");
    }
    Console.WriteLine();
    Console.WriteLine("  the deeper reading -- why we never see a macroscopic cat both dead and alive (rate -2*N*gamma):");
    Console.WriteLine($"  {"N",4} {"rate -2Ng",10} {"1/e time",10}");
    foreach (int nn in new[] { 1, 2, 4, 8, 16, 32, 64 })
        Console.WriteLine($"  {nn,4} {-2.0 * catg * nn,10:0.00} {1.0 / (2.0 * catg * nn),10:0.0000}");
    Console.WriteLine("  the bigger the superposition, the deeper the rate and the shorter the life -- k=1 the slit,");
    Console.WriteLine("  k=N the cat, one law (the empty world's rate; with a Hamiltonian that moves the poles it is the");
    Console.WriteLine("  opening slope, which decoherence then compounds). A real cat is N ~ 10^23: the 'both at once' is");
    Console.WriteLine("  gone before it begins.");
    return;
}

// ---- run mode "spooky": spooky action composed as Field at N=2 + the local pages (the k=2 sighting) ----
// The middle of the triptych (k=1 slit, k=2 pair, k=N cat). The sock drawer (the 00/11 records) is the
// immortal diagonal; the spook |00><11| pays -2*gamma*2 = -2(gamma_A + gamma_B); the two Marginals are
// the local pages, blind to the spook (F70: a k=2 disagreement cannot reach a one-site page). The second
// half runs the LIVING world with only one side watched: the carrier pays exactly the watched side's
// rate while the unwatched page stays I/2. Meaning in docs/quantum/SPOOKY_ACTION_TRANSLATED.md.
if (args.Length > 0 && args[0] == "spooky")
{
    const double spg = 0.05, spdt = 0.05;   // gamma = 0.05: the code convention gamma_0 (a round number standing in for the hardware's ~5e3 Hz)
    var spworld = new World();
    var sp = new SpookyAction(spworld, spg);
    double spook0 = sp.Spook;
    Console.WriteLine("spooky action, composed from the atoms: Field at N=2 + the local pages (Marginal)");
    Console.WriteLine("  the sock drawer |00><00| + |11><11| is the immortal diagonal; the spook |00><11| is the k=2");
    Console.WriteLine($"  coherence, rate {sp.SpookRate:0.00} = -2*gamma*2 = -2(gamma_A+gamma_B) -- twice the slit's k=1, the N=2 cat.");
    Console.WriteLine("  the pages (one-site marginals) are BLIND to it: F70, a two-step disagreement never reaches one page.");
    Console.WriteLine("  Meaning: SPOOKY_ACTION_TRANSLATED.md");
    Console.WriteLine();
    Console.WriteLine($"  gamma = {spg}; the spook 1/e time is 1/(4*gamma) = 5");
    Console.WriteLine($"  {"t",5} {"socks",8} {"spook",8} {"spook/s0",9} {"e^(-4gt)",9} {"pageA off",10} {"pageA diag",11}");
    for (int s = 0; s <= 200; s++)
    {
        if (s % 40 == 0)
            Console.WriteLine($"  {sp.T,5:0.00} {sp.SockDrawer,8:0.000} {sp.Spook,8:0.000} {sp.Spook / spook0,9:0.000} {Math.Exp(sp.SpookRate * sp.T),9:0.000} {sp.PageA.Novelty,10:0.000000} {sp.PageA[0, 0].Real,11:0.000}");
        sp.Watch(spdt);
    }
    Console.WriteLine();
    Console.WriteLine("  the one-sided watching (the living world, Restless): only site B watched, siteGammas = {0, gamma},");
    Console.WriteLine("  H ON (J=1, ZZ on). The poles |00>,|11> are equal-energy H-eigenstates, so the carrier rotates");
    Console.WriteLine("  nothing and pays exactly -2*gamma_B; page A stays I/2 the whole time, as it does under every Z");
    Console.WriteLine("  profile (no k=1 content, H keeps the poles): what the one-sided light changes is the carrier's price:");
    var spw = new Restless(spworld, 2, 1.0, spg, siteGammas: new[] { 0.0, spg }, zz: 1.0);
    spw.Seed(0b00, 0.5); spw.Seed(0b11, 0.5); spw.SeedCoherence(0b00, 0b11, 0.5);
    var spPageA = new Marginal(spw, new[] { 0 });
    double spc0 = spw[0b00, 0b11].Magnitude;
    Console.WriteLine($"  {"t",5} {"carrier",8} {"e^(-2gt)",9} {"pageA[0,0]",11} {"pageA[1,1]",11} {"pageA off",10}");
    for (int tick = 0; tick <= 1000; tick++)
    {
        if (tick % 200 == 0)
            Console.WriteLine($"  {spw.T,5:0.00} {spw[0b00, 0b11].Magnitude / spc0,8:0.000} {Math.Exp(-2.0 * spg * spw.T),9:0.000} {spPageA[0, 0].Real,11:0.000000} {spPageA[1, 1].Real,11:0.000000} {spPageA[0, 1].Magnitude,10:0.000000}");
        if (tick < 1000) spw.Step(0.01);
    }
    Console.WriteLine();
    Console.WriteLine("  something changed in the joint books (the spook paid), nothing changed on the local page.");
    Console.WriteLine();
    Console.WriteLine("  and the DISTANCE? It lives only in the way (the bonds that built the pair), never in the price:");
    Console.WriteLine($"  {"N",4} {"pair-at-ends",13} {"cat k=N",8}");
    foreach (int nn in new[] { 2, 4, 8, 16, 32 })
        Console.WriteLine($"  {nn,4} {-4.0 * spg,13:0.00} {-2.0 * spg * nn,8:0.00}");
    Console.WriteLine("  the pair at the two ends of an N-chain keeps k=2 at any separation (rate flat in the empty world;");
    Console.WriteLine("  with H on it is the exact rate only at N=2, the opening slope beyond); the cat's k=N");
    Console.WriteLine("  grows. The watching reads disagreement, never distance. Meaning: SPOOKY_ACTION_TRANSLATED.md");
    return;
}

// ---- run mode "witness": the record reading (F135 + F136) -- who records, and WHAT ----
// The pointer door's laws read live off pair pages in closed form (no propagator, no eigensolver):
// private watchers must be even, the shared dressers' parity picks the family (all even + write bond
// -> pointer record, all odd -> Bell record, mixed -> dark), the Bell letter alternates YY/XX with
// the dresser count, and the prices are exact (Bell pays both sites, pointer only the witness, the
// writers' watching is free). Proof: docs/proofs/PROOF_RECORD_LETTER_LAW.md (87/87 gates).
if (args.Length > 0 && args[0] == "witness")
{
    var ww = new World();
    const double wg = 0.05;   // the code convention gamma_0 for the priced column
    Console.WriteLine("the witness reading (F135 + F136): who records, and what -- closed form, no propagator");
    Console.WriteLine("  Pointer = Z_S in the witness's equator (ZY). Bell = 1/2 Phi + 1/2 Psi, zero pointer content,");
    Console.WriteLine("  letter = dresser parity (m odd YY, m even XX). RoleSwap = the pendant reads backwards (YZ).");
    Console.WriteLine();
    Console.WriteLine($"  {"world",-36} {"pair",-7} {"family",-10} {"ch",3} {"sign",4} {"bits",7} {"@g=0.05",8}");
    void Row(string name, (int, int, double)[] bonds, int s, int j)
    {
        var w0 = new Witness(ww, bonds, s, j);
        var wp = new Witness(ww, bonds, s, j, wg, wg);
        string ch = w0.Family switch
        {
            Witness.Kind.Pointer => "ZY",
            Witness.Kind.RoleSwap => "YZ",
            Witness.Kind.Bell => $"{w0.Letter}{w0.Letter}",
            _ => "--",
        };
        string sg = w0.Sign == 0 ? "." : (w0.Sign > 0 ? "+" : "-");
        Console.WriteLine($"  {name,-36} ({s},{j})   {w0.Family,-10} {ch,3} {sg,4} {w0.Bits,7:0.000} {wp.Bits,8:0.000}");
    }
    var chain3 = new[] { (0, 1, 1.0), (1, 2, 1.0) };
    Row("chain3, S interior (the leaf law)", chain3, 1, 0);
    Row("chain3, S the pendant (role swap)", chain3, 0, 1);
    Row("triangle, far bond 1 (odd)", new[] { (0, 1, 1.0), (0, 2, 1.0), (1, 2, 1.0) }, 0, 1);
    Row("triangle, far bond 2 (even)", new[] { (0, 1, 1.0), (0, 2, 1.0), (1, 2, 2.0) }, 0, 1);
    Row("square, opposite corners", new[] { (0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 0, 1.0) }, 0, 2);
    Row("K2,1 at ratio 3", new[] { (0, 2, 1.0), (1, 2, 3.0) }, 0, 1);
    Row("K2,2 at ratios (1,3)", new[] { (0, 2, 1.0), (0, 3, 1.0), (1, 2, 1.0), (1, 3, 3.0) }, 0, 1);
    Row("aligned chain5, S interior", new[] { (2, 1, 1.0), (2, 3, 1.0), (1, 0, 2.0), (3, 4, 2.0) }, 2, 1);
    Row("pentagon, any pair", new[] { (0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 4, 1.0), (4, 0, 1.0) }, 0, 1);
    Console.WriteLine();
    Console.WriteLine("  and the sighting the reading surfaced (gated from below before it was written here):");
    Console.WriteLine("  the anti-pointer FANS OUT. Pointer redundancy obeys Law B, R_perfect <= deg(S); Bell");
    Console.WriteLine("  witnesses need not be neighbors. K_{R+1,2} (S and R corners sharing two dressers):");
    var k42 = Enumerable.Range(0, 4).SelectMany(i => new[] { (i, 4, 1.0), (i, 5, 1.0) }).ToArray();
    foreach (int j in new[] { 1, 2, 3 }) Row("K4,2: S + 3 corners, 2 dressers", k42, 0, j);
    Row("K4,2: the witnesses witness too", k42, 1, 2);
    Console.WriteLine("  deg(S) = 2, yet THREE perfect XX bits -- and the corners Bell-record each other: a");
    Console.WriteLine("  Bell-record clique through two shared dressers. The pointer's redundancy is bounded by");
    Console.WriteLine("  the bonds you own; the anti-pointer's is bounded only by who shares your dressers.");
    return;
}

// ---- run mode "group": the mirror group and its antilinear double ----
// F118 + F119 (adopted 2026-07-04): the palindromizer factors, Pi_Z = R o D, and the two generators
// close into the dihedral D4 -- eight signed permutations of the Pauli basis, compared exactly. The
// palindrome splits along the generators (D carries the Hamiltonian sign, R carries the constant),
// the polarity cube's three axes are characters, and the antilinear triangle (theta, conj, dagger)
// docks on as the double D4 x Z2 with the transport law as its engine.
if (args.Length > 0 && args[0] == "group")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 3;
    var gworld = new World();
    var group = new MirrorGroup(gworld, gn);
    var gammas = Enumerable.Range(0, gn).Select(l => 0.3 + 0.2 * l).ToArray();

    static string Ph(System.Numerics.Complex p)
        => p == System.Numerics.Complex.One ? "" : p == -System.Numerics.Complex.One ? "-"
         : p == System.Numerics.Complex.ImaginaryOne ? "i" : "-i";
    static string Rule(MirrorGroup.Member m)
        => string.Join("  ", "IXYZ".Select(c => { var (l, p) = m.ApplySite(c); return $"{c}->{Ph(p)}{l}"; }));

    Console.WriteLine("the mirror group and its antilinear double (F118 + F119, adopted 2026-07-04)");
    Console.WriteLine($"  sources docs/proofs/PROOF_PI_FACTORS_AS_R_TIMES_D.md + PROOF_ANTILINEAR_TRIANGLE.md; N={gn}");
    Console.WriteLine("  the palindromizer factors: Pi_Z = R o D (D the transpose, R the reflection rho -> rho*F).");
    Console.WriteLine("  eight signed permutations of the Pauli basis -- the dihedral D4, phases in {1,-1,i,-i}:");
    var eight = new (MirrorGroup.Member M, string Form)[]
    {
        (MirrorGroup.Identity, "rho"), (MirrorGroup.PiZ, "rho^T * F"), (MirrorGroup.F, "F rho F"),
        (MirrorGroup.PiY, "F * rho^T"), (MirrorGroup.D, "rho^T"), (MirrorGroup.FD, "F rho^T F"),
        (MirrorGroup.R, "rho * F"), (MirrorGroup.FR, "F rho"),
    };
    foreach (var (m, form) in eight)
        Console.WriteLine($"    {m.Name,-4} {form,-10}  {Rule(m)}");

    Console.WriteLine($"  closure |<R,D>| = {MirrorGroup.Closure(MirrorGroup.R, MirrorGroup.D).Count}; " +
        $"Pi_Z = R o D: {MirrorGroup.Compose(MirrorGroup.R, MirrorGroup.D).Equals(MirrorGroup.PiZ)}; " +
        $"D Pi_Z D = Pi_Y (s r s = r^-1): {MirrorGroup.Compose(MirrorGroup.D, MirrorGroup.Compose(MirrorGroup.PiZ, MirrorGroup.D)).Equals(MirrorGroup.PiY)}");
    Console.WriteLine($"  all eight forms vs their operators, every string at N={gn}: worst residual {group.EightFormsWorstResidual():E1}");
    var (right, wrong) = group.PiZOnRho();
    Console.WriteLine($"  Pi_Z on a full rho: rho^T * F holds at {right:E1}; the wrong-sided F * rho^T is rejected at {wrong:0.0}");

    var (dH, dDiss, rH, rDiss) = group.PalindromeSplitResiduals(j: 1.0, delta: 0.7, gammas: gammas);
    Console.WriteLine();
    Console.WriteLine("  the palindrome splits along the generators (XXZ delta=0.7, site-dependent gamma, full basis):");
    Console.WriteLine($"    D  flips L_H (D L_H D = -L_H):              {dH:E1}      D  fixes the dissipator: {dDiss:E1}");
    Console.WriteLine($"    R  fixes L_H:                               {rH:E1}      R  reflects it, carrying the constant");
    Console.WriteLine($"       (R L_diss R = -L_diss - 2*sigma):        {rDiss:E1}   -- the same constant Mirror pays as its price.");

    Console.WriteLine();
    Console.WriteLine("  the cube of characters: bit_a = char(Ad_Z^N), bit_b = char(Ad_X^N = F), y_par = char(D);");
    int truly = PauliMode.Enumerate(gworld, gn, 0.5).Count(m =>
        MirrorGroup.D.Apply(m.Letters).Phase == System.Numerics.Complex.One
        && MirrorGroup.FD.Apply(m.Letters).Phase == System.Numerics.Complex.One);
    Console.WriteLine($"  the truly cell = the joint-fixed cell of the diagonal mirror pair (D, FD): {truly} of {1 << (2 * gn)} strings at N={gn}.");

    var triangle = new AntilinearTriangle(gworld, gn);
    Console.WriteLine();
    Console.WriteLine("  the antilinear triangle (theta transpose, conj bar, dagger adjoint; dagger = theta o conj):");
    Console.WriteLine("    graded by ell (linearity) and m (multiplicativity): theta (+,-), conj (-,+), dagger (-,-);");
    Console.WriteLine($"    the transport law mu o L_H o mu = ell*m * L_(mu H), non-Hermitian H: worst {triangle.TransportWorstResidual():E1}");
    Console.WriteLine($"    the dephasing dissipator is fixed by all three: worst {triangle.DissipatorFixedWorstResidual(gammas):E1}");
    var (herm, nonHerm) = triangle.FixedPointCollapse();
    Console.WriteLine($"    fixed-point collapse H^T = H-bar iff H = H-dagger: Hermitian {herm:E1}, non-Hermitian split {nonHerm:0.0}");
    var doubled = MirrorGroup.Closure(MirrorGroup.R, MirrorGroup.D, MirrorGroup.K);
    Console.WriteLine($"    the double <R, D, K>: order {doubled.Count}, antilinear members {doubled.Count(m => m.Antilinear)} -- D4 x Z2.");
    Console.WriteLine("  (outside this object: the letter S3 does not normalize D4; its coherence-space closure has order 768/gcd(N,4).)");
    return;
}

// ---- run mode "klein": the parameter-side Klein V4 ----
// F91 + F92 + F93 (adopted 2026-07-04): on each parameter axis (gamma per site, J per bond, h per
// site) the palindromic mirror F71 and the anti-palindromic reshuffle R90 generate a Klein V4, and
// the proofs' sharper law is entry-wise: the F71-refined DIAGONAL blocks of L depend only on the
// pair-sums, so the whole anti-palindromic orbit shares one set of diagonal blocks, cell for cell;
// the breaking lives in the cross-blocks only. No eigensolver anywhere.
if (args.Length > 0 && args[0] == "klein")
{
    int kn = args.Length > 1 ? int.Parse(args[1]) : 6;
    var kworld = new World();
    var klein = new ParameterKlein(kworld, kn);

    static double[] Flat(int len, double v) => Enumerable.Repeat(v, len).ToArray();
    static double[] AntiProfile(int len, double avg, double amp)      // pair-sums 2*avg by construction
    {
        var x = Flat(len, avg);
        for (int l = 0; l < len / 2; l++)
        {
            double d = amp * (l % 2 == 0 ? 1.0 : -0.6) * (l + 1);
            x[l] = avg - d;
            x[len - 1 - l] = avg + d;
        }
        return x;
    }

    Console.WriteLine("the parameter-side Klein V4 (F91 + F92 + F93, adopted 2026-07-04)");
    Console.WriteLine($"  sources docs/proofs/PROOF_F91_GAMMA_NINETY_DEGREES.md + the J/h twins; N={kn}");
    Console.WriteLine("  two commuting involutions on a parameter axis: F71 (reverse) and R90 (x -> 2 avg - reverse);");
    Console.WriteLine("  the anti-palindromic class (every pair-sum = 2 avg) is exactly the FIXED-POINT set of R90.");
    var gLadder = AntiProfile(kn, 0.45, 0.05);
    Console.WriteLine($"  witness gamma profile: [{string.Join(", ", gLadder.Select(v => v.ToString("0.000")))}]  (pair-sums all 0.900)");
    Console.WriteLine($"  R90 fixes it pointwise: {gLadder.Zip(ParameterKlein.Reshuffle(gLadder)).All(p => Math.Abs(p.First - p.Second) < 1e-12)}; the mirror fixes it: {gLadder.SequenceEqual(ParameterKlein.Mirror(gLadder))}");

    var jFlat = Flat(kn - 1, 1.0);
    var hZero = Flat(kn, 0.0);
    var gFlat = Flat(kn, 0.45);
    Console.WriteLine();
    Console.WriteLine("  the entry-wise law (worst refined-diagonal-block cell difference, ALL (p,q) blocks):");
    Console.WriteLine($"    F91 gamma: uniform vs anti-palindromic  {klein.DiagonalBlocksResidual(gFlat, jFlat, hZero, gLadder, jFlat, hZero):E1}   (identical, cell for cell)");
    var gBroken = (double[])gLadder.Clone();
    (gBroken[0], gBroken[1]) = (gBroken[1], gBroken[0]);               // same sum, wrong pair-sums
    if (kn > 2)                                                       // at N = 2 there is one pair, and one total is one pair-sum
        Console.WriteLine($"    F91 gamma: uniform vs pair-sum-broken   {klein.DiagonalBlocksResidual(gFlat, jFlat, hZero, gBroken, jFlat, hZero):0.000}   (rejected: same total, wrong pair-sums)");
    var jAnti = AntiProfile(kn - 1, 1.0, 0.08);
    if (kn > 2)                                                       // at N = 2 there is one bond, and both profiles are the uniform chain
        Console.WriteLine($"    F92 J:     uniform vs anti-palindromic  {klein.DiagonalBlocksResidual(gFlat, jFlat, hZero, gFlat, jAnti, hZero):E1}");
    var hAnti = AntiProfile(kn, 0.3, 0.07);
    Console.WriteLine($"    F93 h:     uniform vs anti-palindromic  {klein.DiagonalBlocksResidual(gFlat, jFlat, Flat(kn, 0.3), gFlat, jFlat, hAnti):E1}");
    Console.WriteLine();
    Console.WriteLine("  where the breaking went (the worst F71 cross-block cell):");
    Console.WriteLine($"    uniform gamma:          {klein.CrossBlockNorm(gFlat, jFlat, hZero):E1}   (F71 exact: no cross-block at all)");
    Console.WriteLine($"    anti-palindromic gamma: {klein.CrossBlockNorm(gLadder, jFlat, hZero):0.000}   (F71 broken: L's own levels move)");
    Console.WriteLine("  the spectral invariance (the registry's F91-F93 statement) is the corollary: identical blocks,");
    Console.WriteLine("  identical spectra of the blocks. The levels of L itself do move: the cross-blocks reach them.");
    return;
}

// ---- run mode "sorting": the mirror's order-sorting law (F131, Theorem A) ----
// Adopted 2026-07-16 from PROOF_MIRROR_ORDER_SORTING.md: mirror conjugation reflects a parameter
// scan, (R x R) L(base + t*dir) (R x R) = L(base - t*dir) for an R-odd direction, so for an
// operator-R-even preparation the response sorts by the readout parity q into four cells:
// (+,-) EVEN in t, (-,-) ODD in t, (-,+) IDENTICALLY ZERO, (+,+) generic. Trajectory face only,
// twin RK4 on the gamma axis; Theorem B (antiunitary, the zeta^2 law) and the spectral-evenness
// corollary stay in the main repo. No eigensolver anywhere.
if (args.Length > 0 && args[0] == "sorting")
{
    int sn = args.Length > 1 ? int.Parse(args[1]) : 5;
    var sworld = new World();
    var sorting = new OrderSorting(sworld, sn);

    Console.WriteLine("the mirror's order-sorting law (F131 Theorem A, adopted 2026-07-16)");
    Console.WriteLine($"  source docs/proofs/PROOF_MIRROR_ORDER_SORTING.md + gate simulations/mirror/mirror_order_sorting.py; N={sn}");
    Console.WriteLine("  a mirror does not throw information away, it sorts it: for an R-odd scan direction");
    Console.WriteLine("  (sigma_eff = -1) and an operator-R-even preparation, <O>(t) = q * <O>(-t) at every time.");
    Console.WriteLine();

    var gBase = OrderSorting.SymmetricBase(sn);
    var gOdd = OrderSorting.OddDirection(sn);
    Console.WriteLine($"  R-even gamma base:    [{string.Join(", ", gBase.Select(v => v.ToString("0.000")))}]");
    Console.WriteLine($"  R-odd scan direction: [{string.Join(", ", gOdd.Select(v => v.ToString("+0.000;-0.000;0.000")))}]  (t = 0.30)");
    Console.WriteLine();

    var rep = sorting.Run();
    Console.WriteLine($"  T0 the conjugation identity (pencil face, all (p,q) blocks): residual {rep.ConjugationResidual:E1}");
    Console.WriteLine();
    Console.WriteLine("  the four cells (twin RK4, readouts O_even = Z_0 + Z_last (q=+1), O_odd = Z_0 - Z_last (q=-1)):");
    Console.WriteLine($"    (+,-) EVEN response:  |<O_even>(+t) - <O_even>(-t)|  {rep.EvenCellResidual:E1}   (even orders only)");
    Console.WriteLine($"    (-,-) ODD  response:  |<O_odd>(+t) + <O_odd>(-t)|   {rep.OddCellResidual:E1}   (odd orders only,");
    Console.WriteLine($"          non-vacuous: max |<O_odd>| = {rep.OddMagnitude:0.0000})");
    Console.WriteLine($"    (-,+) the ZERO cell:  R-even generator, every tick   {rep.ZeroCellWorst:E1}   (a pure selection rule)");
    Console.WriteLine($"    (+,+) generic:        R-even direction responds      {rep.GenericGap:0.0000}   (no constraint, O(1) from below)");
    Console.WriteLine();
    Console.WriteLine("  the leak (the hypothesis is the physics): prep = R-even + eps * (R-odd) opens the forbidden");
    Console.WriteLine($"  odd channel EXACTLY affine in eps: slope {rep.LeakSlope:+0.000E+0;-0.000E+0}, eps-halving ratio {rep.LeakRatio:0.000000}");
    Console.WriteLine();
    Console.WriteLine("  boundary: Theorem B (the antiunitary column, the zeta^2 anti-protection law on the Floquet");
    Console.WriteLine("  step) pays tracking hypotheses and stays in the main repo (PROOF_ZETA2_ANTI_PROTECTION.md);");
    Console.WriteLine("  the spectral evenness is the eigensolver face of the same identity, cited as Inherited (F91-F93");
    Console.WriteLine("  are in-world via ParameterKlein: identical diagonal blocks are the stronger sub-object law).");
    return;
}

// ---- run mode "hardness": the hardness of the palindrome ----
// The F87 bloc (adopted 2026-07-04): the spectral trichotomy truly/soft/hard, read WITHOUT a
// spectrum -- the GF(2)[x] valuation (F115), the letter-parity purity rules (F107/F109), the cell
// rules (F110/F111), and the trace face of the all-gamma converse (F117). Two independent
// eigensolver-free certificates, shown agreeing on the K3 trio.
if (args.Length > 0 && args[0] == "hardness")
{
    var hworld = new World();
    var hardness = new Hardness(hworld);

    Console.WriteLine("the hardness of the palindrome (the F87 bloc, adopted 2026-07-04)");
    Console.WriteLine("  sources PROOF_F103_F87_Z2_CUBED_REFINEMENT.md sections 6-7 (+ 7.7 = F115), PROOF_F87_WINDOWED_");
    Console.WriteLine("  MONOMIAL_CONVERSE.md section 5 (F117), PROOF_F107/F109; the spectral classifier itself stays outside.");
    Console.WriteLine();
    Console.WriteLine("  the valuation face (F115): a diagonal-cell pair is hard, from its window floor on, iff its");
    Console.WriteLine("  X/Y window masks have DIFFERENT (1+x)-adic valuations -- on N >= 2k-2 the verdict in one subtraction. the K3 trio:");
    var trio = new (string Name, ulong Mask)[] { ("XXZ", 0b011), ("XZX", 0b101), ("ZXX", 0b110) };
    foreach (var (name, mask) in trio)
        Console.WriteLine($"    {name}: mask {Convert.ToString((long)mask, 2).PadLeft(3, '0')} -> v = {Hardness.Valuation(mask)}");
    foreach (var (i, j2) in new[] { (0, 2), (0, 1), (1, 2) })
        Console.WriteLine($"    ({trio[i].Name}, {trio[j2].Name}): {(Hardness.IsHardPair(trio[i].Mask, trio[j2].Mask) ? "HARD" : "soft")}");
    Console.WriteLine($"  hard mask-pairs on N >= 2k-2 (A203241) k=4,5,6: {Hardness.HardMaskPairCount(4)}, {Hardness.HardMaskPairCount(5)}, {Hardness.HardMaskPairCount(6)}; dressed: {Hardness.DressedHardCount(4)}, {Hardness.DressedHardCount(5)}, {Hardness.DressedHardCount(6)}");
    Console.WriteLine($"  obstruction ceiling min(2W-1, 2k-3): k=3,W=2 -> {Hardness.ObstructionCeiling(3, 2)} (the always-triangle)");
    var floors = new SortedDictionary<int, int>();
    for (ulong a = 1; a < 16; a++)
        for (ulong b = a + 1; b < 16; b++)
            if (System.Numerics.BitOperations.PopCount(a) % 2 == 0 && System.Numerics.BitOperations.PopCount(b) % 2 == 0
                && Hardness.WindowFloor(a, 4, b, 4) is int f)
                floors[f] = floors.GetValueOrDefault(f) + 1;
    Console.WriteLine($"  the window floor (F173 Theorem B): the k=4 cross-class pairs {string.Join(", ", floors.Select(kv => $"{kv.Value} from N = {kv.Key}"))}; " +
                      $"IXZX+XIZX from N = {Hardness.WindowFloor(0b1010, 4, 0b1001, 4)}");
    Console.WriteLine();
    Console.WriteLine("  the cube face: truly forces y_par=0 under every dephase letter (F107); the mother sector's");
    Console.WriteLine("  non-truly side is all-odd, y_par=1 (F109); hard Klein-homogeneous pairs live ONLY in the letter's own Klein");
    Console.WriteLine($"  cell -- Z->{Hardness.DiagonalCell('Z')}, X->{Hardness.DiagonalCell('X')}, Y->{Hardness.DiagonalCell('Y')} -- with the Y-inversion (F110):");
    Console.WriteLine($"  k=3 split {Hardness.HardSplitK3} (N-stable from N=4, F103 = F105 bit-exact); k=N=4 fully pure 228:0 by the");
    Console.WriteLine($"  pure-D template rule (F111): 528 pairs = {Hardness.TemplateDecompositionK4} (pure-pure + pure-mixed hard, mixed-mixed soft).");
    Console.WriteLine();
    Console.WriteLine("  the trace face (F117): odd power-sums of M = A + gamma*Q -- traces, never eigenvalues.");
    double p3 = hardness.OddPowerSums(new[] { "ZII".ToCharArray() }, n: 3, j: 1.0, gamma: 0.5, upToOdd: 3)[1];
    Console.WriteLine($"    the cell-free m=3 face, H = Z_0 at N=3: p_3 = {p3:0.0} = 6*4^N*gamma = {6.0 * 64 * 0.5:0.0} (any single-site Z breaks the palindrome at every gamma)");
    var soft = hardness.OddPowerSums(new[] { "XXZ".ToCharArray(), "ZXX".ToCharArray() }, n: 4, j: 1.0, gamma: 0.5, upToOdd: 9);
    var hard = hardness.OddPowerSums(new[] { "XXZ".ToCharArray(), "XZX".ToCharArray() }, n: 4, j: 1.0, gamma: 0.5, upToOdd: 9);
    Console.WriteLine($"    soft (XXZ,ZXX) at N=4: p_1..p_9 = [{string.Join(", ", soft.Select(v => v.ToString("0.0###")))}] -- all vanish (spec symmetric)");
    Console.WriteLine($"    hard (XXZ,XZX) at N=4: p_1..p_9 = [{string.Join(", ", hard.Select(v => v.ToString("0.0###")))}]");
    Console.WriteLine($"    the deg-1 ladder is SILENT (p_7 = 0: silence is not softness); m* = 2*girth+3 = 9 fires through the");
    Console.WriteLine($"    d=3 class: p_9 = {hard[4]:0} = 2064384 * gamma^3 (the F117 CRT integer, a single positive monomial:");
    Console.WriteLine("    hard at EVERY gamma). the two certificates -- GF(2) valuation and integer traces -- agree pair for pair.");
    return;
}

// ---- run mode "router": the golden ceiling router ----
// F116 (adopted 2026-07-04): the two Z-middle ceiling cases are palindromized LOCALLY by the
// period-4 [a,a,b,b] router on the golden locus; the whole family is metallic, r(c) = the metallic
// mean. Shown here: the window lemma at all four offsets, the locus gating the frame, and the
// dense two-sided end-to-end (previously Python-only) at N=5 with site-dependent rates.
if (args.Length > 0 && args[0] == "router")
{
    var rworld = new World();
    var router = new Router(rworld);
    var phi = Formulas.F116_MetallicMean(1.0);

    Console.WriteLine("the golden ceiling router (F116, adopted 2026-07-04)");
    Console.WriteLine("  source docs/proofs/PROOF_CEILING_GOLDEN_ROUTER.md sections 1-3 + 8; the ceiling cases");
    Console.WriteLine("  XZX+XZY+YZX (and the X<->Y sibling) are soft on the open chain, and LOCALLY so: W = (x)_l q_{l mod 4},");
    Console.WriteLine($"  frame [a,a,b,b] with a = phi X + Y, b = X - phi Y on the golden locus; q^2 = -(2+phi) I = {-(2 + phi):0.000} I.");
    Console.WriteLine();
    Console.WriteLine("  the window lemma ({Q_k, S} = 0 at all four offsets, the 64-dim window space):");
    Console.WriteLine($"    golden (c=1):  worst offset norm = {Router.WindowAnticommutatorNorm(1.0, phi, sibling: false):E1}");
    Console.WriteLine($"    the sibling:   worst offset norm = {Router.WindowAnticommutatorNorm(1.0, phi, sibling: true):E1}");
    Console.WriteLine("  the metallic family on the soft line t2 = t3, r(c) = (c + sqrt(c^2+4))/2 (F116_MetallicMean):");
    foreach (double c in new[] { 0.0, 1.0, 2.0, 3.0 })
    {
        double rc = Formulas.F116_MetallicMean(c);
        string name = c == 1.0 ? "golden phi" : c == 2.0 ? "silver 1+sqrt2" : c == 3.0 ? "bronze" : "the 45-degree frame";
        Console.WriteLine($"    c={c:0.0}: r = {rc:0.000000} ({name}); on the locus {Router.WindowAnticommutatorNorm(c, rc, false):E1}, off it (r+0.25) {Router.WindowAnticommutatorNorm(c, rc + 0.25, false):0.00}");
    }
    Console.WriteLine();
    Console.WriteLine("  the two-sided dense end-to-end (the proof's section 2; previously Python-only):");
    var gammas = Enumerable.Range(0, 5).Select(l => 0.3 + 0.15 * l).ToArray();
    var (chiralP, chiralQ, conjugation) = router.DenseResiduals(n: 5, c: 1.0, gammas);
    Console.WriteLine($"    N=5, site-dependent gammas: P H P^-1 = -H at {chiralP:E1}, Q H Q^-1 = -H at {chiralQ:E1},");
    Console.WriteLine($"    W L W^-1 = -L - 2 sigma on the full Pauli basis at {conjugation:E1}.");
    Console.WriteLine("  the palindrome is realized by a LOCAL period-4 product -- no non-local mirror needed: the");
    Console.WriteLine("  ceiling arc's 6 -> 4 -> 2 -> 0 closes, and the soft line's whole frame family is metallic.");
    return;
}

// ---- run mode "anti": the rules turned around ----
// The mirror's rho-level face: run the SAME living world twice, once watching disagreement (the rule,
// rate -2*gamma*k) and once watching AGREEMENT (the rule turned around, rate -2*gamma*(N-k)). The
// mirror guarantees the anti-world is the old world read through the bra complement, entry for entry:
// nothing was taken, the rule only wears its complement. The conservation law moves with it: the
// normal world keeps its trace (the diagonal is immortal), the anti-world keeps its ANTI-trace (the
// anti-diagonal, k = N, the GHZ-like maximal disagreement) while its trace dies.
if (args.Length > 0 && args[0] == "anti")
{
    int an = args.Length > 1 ? int.Parse(args[1]) : 3;
    const double aj = 1.0, ag = 0.5, adt = 0.05;
    const int aticks = 40;
    var aworld = new World();
    int s = 1, sbar = (1 << an) - 1 - s;                 // |0..01> and its complement |1..10>

    var normal = new Restless(aworld, an, aj, ag);
    normal.Seed(s, 0.5); normal.Seed(sbar, 0.5);         // structure: two populations, trace 1

    var anti = new Restless(aworld, an, aj, ag, antiWatching: true);
    anti.SeedCoherence(s, sbar, 0.5);                    // the SAME state read through X^N: |s><sbar| + twin

    Console.WriteLine("the rules turned around (the mirror's rho-level face)");
    Console.WriteLine($"  N={an}, J={aj}, gamma={ag}, dt={adt}; normal rule: rate -2*gamma*k (disagreement watched);");
    Console.WriteLine($"  turned rule: rate -2*gamma*(N-k) (AGREEMENT watched). the mirror says: anti(t) = normal(t) * X^N, exactly.");
    Console.WriteLine($"  {"t",5} {"trace(normal)",14} {"antitrace(normal)",18} {"trace(anti)",12} {"antitrace(anti)",16}");
    for (int tick = 0; tick <= aticks; tick++)
    {
        if (tick % 5 == 0)
            Console.WriteLine($"  {normal.T,5:0.00} {normal.Structure,14:0.000000} {normal.AntiStructure,18:0.000000} {anti.Structure,12:0.000000} {anti.AntiStructure,16:0.000000}");
        if (tick == aticks) break;
        normal.Step(adt); anti.Step(adt);
    }

    // the exact read-through: anti(i,j) must equal normal(i, complement j), entry for entry.
    double worstMatch = 0;
    int adim = 1 << an;
    for (int i = 0; i < adim; i++)
        for (int j = 0; j < adim; j++)
            worstMatch = Math.Max(worstMatch, (anti[i, j] - normal[i, adim - 1 - j]).Magnitude);
    Console.WriteLine($"  read-through check at t={normal.T:0.00}: worst |anti(i,j) - normal(i,~j)| = {worstMatch:E1}");

    var hn = normal.WeightByDisagreement();
    var ha = anti.WeightByDisagreement();
    Console.WriteLine($"  k-histogram normal: [{string.Join(", ", hn.Select(v => v.ToString("0.000")))}]");
    Console.WriteLine($"  k-histogram anti:   [{string.Join(", ", ha.Select(v => v.ToString("0.000")))}]  (the normal one, read backward)");
    Console.WriteLine("  the trace died in the anti-world; the anti-trace lives there instead. the law was not taken, it moved");
    Console.WriteLine("  to the anti-diagonal -- the rule turned around is the same rule wearing its complement.");
    return;
}

// ---- run mode "lattice": the bridged lattice of worlds (the Klein V4 of watchings, run dynamically) ----
// The engine beat the fourth play offered (2026-07-16): e / L / R / LR run side by side, e and LR
// under the normal rule (-2*gamma*k), L and R under the turned one (-2*gamma*(N-k)); every edge is
// an exact always-open identity ([H, X^N] = 0), the V4 composes at the rho level, the dagger
// exchanges the one-sided readings, and the carried unit moves from the trace to the anti-trace.
if (args.Length > 0 && args[0] == "lattice")
{
    int ln = args.Length > 1 ? int.Parse(args[1]) : 3;
    var lworld = new World();
    var lattice = new Lattice(lworld, ln);
    int lseed = 1;

    Console.WriteLine("the bridged lattice of worlds (the Klein V4 of watchings, run dynamically)");
    Console.WriteLine($"  N={ln}, J={lattice.J}, gamma={lattice.Gamma}, seed |0..01>; four worlds, four RK4 loops:");
    Console.WriteLine("    e  = rho(t)            normal rule -2*gamma*k       (disagreement watched)");
    Console.WriteLine("    L  = X^N rho(t)        turned rule -2*gamma*(N-k)   (the ket-side reading)");
    Console.WriteLine("    R  = rho(t) X^N        turned rule -2*gamma*(N-k)   (the bra-side reading, the anti-world)");
    Console.WriteLine("    LR = X^N rho(t) X^N    normal rule -2*gamma*k       (the double turn, home)");
    Console.WriteLine();

    var rep = lattice.Run(lseed, dt: 0.05, ticks: 40);
    Console.WriteLine("  the bridges (worst over ALL 41 ticks, every cell):");
    Console.WriteLine($"    L(t)[i,j]  = e(t)[~i, j]    {rep.WorstBridgeL:E1}");
    Console.WriteLine($"    R(t)[i,j]  = e(t)[i, ~j]    {rep.WorstBridgeR:E1}");
    Console.WriteLine($"    LR(t)[i,j] = e(t)[~i, ~j]   {rep.WorstBridgeLR:E1}");
    Console.WriteLine($"    L o R = LR = R o L          {rep.WorstComposition:E1}   (the V4 composes at the rho level)");
    Console.WriteLine($"    L(t) = R(t)-dagger          {rep.WorstDagger:E1}   (the dagger exchanges the legs, F119 read here)");
    Console.WriteLine($"    vertex separation           {rep.VertexSeparation:0.000}   (four genuinely different matrices)");
    Console.WriteLine();
    Console.WriteLine("  the carried unit (worst |1 - unit| over the run):");
    Console.WriteLine($"    trace at e:  {rep.WorstUnitE:E1}    trace at LR:  {rep.WorstUnitLR:E1}");
    Console.WriteLine($"    anti-trace at L: {rep.WorstUnitL:E1}    anti-trace at R: {rep.WorstUnitR:E1}");
    Console.WriteLine();
    Console.WriteLine($"  k-histogram e: [{string.Join(", ", rep.HistogramE.Select(v => v.ToString("0.000")))}]");
    Console.WriteLine($"  k-histogram L: [{string.Join(", ", rep.HistogramL.Select(v => v.ToString("0.000")))}]  (the e one, read backward)");
    Console.WriteLine();
    Console.WriteLine("  the opening law (experiments/mirror/LATTICE_OPENING_LAW.md): on the cat pair cos|0..0> + sin|1..1>,");
    Console.WriteLine("  opening(t) = max(cos^2, sin^2) - cos*sin*e^(-2*N*gamma*t) -- the heavier sock minus the LIVING spook;");
    Console.WriteLine($"  worst |measured - closed form| at theta = 30/45 deg: {lattice.OpeningLawDeviation(Math.PI / 6, 0.05, 40):E1} / {lattice.OpeningLawDeviation(Math.PI / 4, 0.05, 40):E1}  (J-free: the cat sector is H-dead)");
    Console.WriteLine();
    Console.WriteLine($"  the discriminator: the R reading under the WRONG (normal) rule breaks its bridge at {lattice.BrokenBridgeR(lseed, 0.05, 40):0.000}");
    Console.WriteLine("  -- the watching assignment is load-bearing. the conservation law is never lost, it moves:");
    Console.WriteLine("  trace at e/LR, anti-trace at L/R; the immortal set moves with it (diagonal there, anti-diagonal here).");
    return;
}

// ---- run mode "gammafold": the pair of mirrors on the gamma axis ----
// Adopted 2026-07-21 (the F134/F139 arc's home-side move): s (gamma -> -gamma, the gain turn) and
// s0 (the anti-watch turn) chain through L_anti(gamma) = L(-gamma) - 2*sigma*Id; the trajectory
// wears the shift as the scalar veil rho_anti(t) = e^(-2*sigma*t) * rho_gain(t). At fixed sigma,
// the formal rate-line reflections make the dihedral translation by 2*sigma. On physical profiles,
// gain changes sigma and commutes with the anti-watch rule turn.
if (args.Length > 0 && args[0] == "gammafold")
{
    int fn = args.Length > 1 ? int.Parse(args[1]) : 3;
    var fworld = new World();
    var fold = new GammaFold(fworld, fn);

    Console.WriteLine("the pair of mirrors on the gamma axis (the F134/F139 home-side move, adopted 2026-07-21)");
    Console.WriteLine($"  N={fn}, J={fold.J}, site profile gamma_l = 0.2 + 0.1*l (non-uniform: per-site is load-bearing), sigma = {fold.Sigma:0.000}");
    Console.WriteLine("    s   : gamma -> -gamma        the gain turn (reflection through the unwatched zero)");
    Console.WriteLine("    s0  : the anti-watch turn    agreement watched (the Lattice's turned rule)");
    Console.WriteLine();

    var ml = fold.MaskLaws();
    Console.WriteLine("  the mask level (entry-wise rate arithmetic, no eigensolver):");
    Console.WriteLine($"    L_anti(g) = L(-g) - 2*sigma*Id     {ml.WorstIdentity:E1}   (the generator identity, every cell)");
    Console.WriteLine("    formal rate line with sigma held fixed through composition:");
    Console.WriteLine($"      s0(s0(r)) = r                    {ml.WorstInvolution:E1}");
    Console.WriteLine($"      s(s0(r))  = r + 2*sigma          {ml.WorstTranslation:E1}");
    Console.WriteLine($"      step 2*sigma = {ml.Step:0.000}; s0 fixes r = -sigma, the palindrome center.");
    Console.WriteLine("    on (profile, rule), gain negates sigma and commutes with anti-watch;");
    Console.WriteLine("    their physical composite squares to identity.");
    Console.WriteLine();

    // the per-site turns (built 2026-08-20): what happens when only ONE sign is turned.
    Console.WriteLine("  the PER-SITE turns s_l (the move the two whole-profile mirrors cannot make):");
    for (int l = 0; l < fn; l++)
    {
        var st = fold.SiteTurn(l);
        Console.WriteLine($"    s_{l}: acts on {st.CellsWhereSiteDiffers} of "
            + $"{st.CellsWhereSiteDiffers + st.CellsWhereSiteAgrees} cells (the half where site {l} "
            + $"differs), each by {st.Step:0.000} = 4*gamma_{l}   floating residual {st.WorstStepResidual:E1}");
    }
    var sg = fold.SiteTurnGroup();
    Console.WriteLine();
    Console.WriteLine("  on the PROFILE the turn is unconditional:");
    Console.WriteLine($"    composing all {fn} turns gives s, r -> -r          {sg.WorstCompositeResidual:E1}");
    Console.WriteLine($"    sigma(s_S g) = sigma - 2*sum_S g   floating residual {sg.WorstSigmaResidual:E1}");
    Console.WriteLine($"    they generate (Z/2)^support: support {sg.Support}, orbit {sg.OrbitSize}, "
        + $"involutions {sg.AllInvolutions}, commuting {sg.AllCommute}");
    Console.WriteLine("    site turns commute with anti-watch on the full (profile, rule) family.");
    Console.WriteLine();
    Console.WriteLine("  on the RATE AXIS it has a shadow only under a condition:");
    Console.WriteLine($"    subset sums of the support all distinct (exact):   {sg.SupportSumsDistinct}");
    Console.WriteLine($"    the same for the whole profile (sufficient, not necessary): {sg.WholeProfileSumsDistinct}");
    Console.WriteLine($"    so every s_l descends to the rate axis:            {sg.DescendsToRateAxis}");
    Console.WriteLine($"    the rate spectrum holds {sg.DistinctRateValues} values"
        + (sg.DistinctRateValues == fn + 1
            ? $" = N+1, so gamma is uniform here and only HOW MANY sites disagree is visible"
            : ""));
    if (sg.DescendsToRateAxis)
    {
        Console.WriteLine($"    each shadow is PIECEWISE: at most {sg.PieceCount} pieces; largest-magnitude signed shift "
            + $"{sg.PieceShift:G17}");
        Console.WriteLine("    each shadow joins the spectra of two profiles; it is not a reflection of one fixed rate line.");
    }
    else
    {
        Console.WriteLine("    no rate-only shadow here. Try a profile whose");
        Console.WriteLine("    subset sums are distinct, for instance 0.125, 0.25, 0.5, 1.0.");
    }
    Console.WriteLine("    NOTE on this default, and it is worth one line because it nearly fooled the");
    Console.WriteLine("    author twice: the profile is WRITTEN as 0.2 + 0.1*l, an arithmetic progression,");
    Console.WriteLine("    and a progression's subset sums collide (0.2 + 0.5 = 0.3 + 0.4), so the intent is");
    Console.WriteLine("    not dissociated. What is STORED is not the intent: 0.2 + 0.1 evaluates to");
    Console.WriteLine("    0.30000000000000004, one ulp off, and that ulp makes the stored profile");
    Console.WriteLine("    dissociated after all. The criterion above reads what is stored, exactly.");
    Console.WriteLine("    On the formal fixed-sigma rate line s and s0 are reflections; a single site turn");
    Console.WriteLine("    is not one. Physical profile/rule turns instead form commuting involutions.");
    Console.WriteLine();

    var rep = fold.Run(seed: 1, dt: 0.02, ticks: 50);
    Console.WriteLine("  the trajectory level (twin RK4, worst over every probed tick):");
    Console.WriteLine($"    rho_anti(t) = e^(-2*sigma*t) * rho_gain(t)    {rep.WorstVeil:E1}");
    Console.WriteLine($"    gain/anti novelty at t=1: {rep.NoveltyRatio:0.000}  (= e^(+2*sigma); gain trace stays 1, anti-watch trace wears e^(-2*sigma*t))");
    Console.WriteLine($"    anti-vs-gain separation at t=1: {rep.VertexSeparation:0.000}  (the veil is not vacuous)");
    Console.WriteLine($"    the discriminator: the veil against the NORMAL (+gamma) world misses by {rep.BrokenFlip:0.000}");
    Console.WriteLine("    -- the gain flip is load-bearing, not decoration.");
    Console.WriteLine();
    Console.WriteLine($"  the cross-dock: X^N rho(t) = e^(-2*sigma*t) * gain-run(X^N rho0)   {fold.ReadThroughVeil(1, 0.02, 50):E1}");
    Console.WriteLine("  -- the watched world read through the complement IS the gain world in the price veil.");
    Console.WriteLine("  (a different object from the F1 fold: Pi flips the sign of L_H; this keeps H and flips only gamma.)");
    return;
}

// ---- run mode "scale": the complexity wall and the cut ----
// Why the full-spectrum side hit the wall and a state's dynamics did not. full = 4^N (the whole Liouvillian
// an eigendecomposition tackles); single-exc = the (1,1) block a one-excitation state lives in (N^2,
// polynomial); half-fill = the largest block C(N,N/2)^2 (the spectrum's irreducible core, still exponential).
if (args.Length > 0 && args[0] == "scale")
{
    var sworld = new World();
    Console.WriteLine("the complexity wall and the cut (why the full spectrum hit it, a state's dynamics did not)");
    Console.WriteLine($"  {"N",3} {"full 4^N",13} {"single-exc",11} {"forbidden",10} {"half-fill",11} {"hf forbidden",13}");
    for (int n = 2; n <= 12; n++)
    {
        long full = 1L << (2 * n);
        long se = new Block(sworld, n, 1, 1).Size;          // N^2, the one-excitation block
        long hf = new Block(sworld, n, n / 2, n / 2).Size;  // C(N,N/2)^2, the largest block
        Console.WriteLine($"  {n,3} {full,13} {se,11} {100.0 * (full - se) / full,9:0.00}% {hf,11} {100.0 * (full - hf) / full,11:0.000}%");
    }
    Console.WriteLine("  single-exc: N^2 -- a one-excitation state runs in a polynomial corner, tractable at any N.");
    Console.WriteLine("  half-fill: ~(2/pi) 4^N/N at even N -- the full spectrum needs it, so the spectrum stays exponential.");
    Console.WriteLine("  the wall was global (all 4^N, the spectrum); a single state's dynamics is block-local.");
    return;
}

// ---- run mode "topo": play with the geometry (who can reach whom) ----
// Same handshake and seed, different bonds. All excitation-conserving, so all share the block cut (F63);
// only the dynamics -- how fast novelty is born and spreads -- differs.
if (args.Length > 0 && args[0] == "topo")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 4;
    const double gj = 1.0, gg = 0.5, dt = 0.05;
    var tworld = new World();
    Console.WriteLine($"playing with the geometry (who can reach whom): N={gn}, seed |0...01>, J={gj}, gamma={gg}");
    Console.WriteLine("  same handshake, different bonds. all excitation-conserving -> the same block cut (F63);");
    Console.WriteLine("  only the dynamics differs. (seed site 0 is the chain's endpoint, but the star's hub.)");
    Console.WriteLine($"  {"topology",9} {"bonds",6} {"alive",6} {"forbidden",10}   novelty at t = 0.25 / 0.50 / 1.00");
    foreach (var name in new[] { "chain", "ring", "star", "complete" })
    {
        var rest = new Restless(tworld, gn, gj, gg, Topology.Named(name, gn));
        rest.Seed(1);
        var snap = new double[3];
        int[] marks = { 5, 10, 20 };
        int mi = 0;
        for (int tick = 0; tick <= 20; tick++)
        {
            if (mi < marks.Length && tick == marks[mi]) snap[mi++] = rest.Novelty;
            rest.Step(dt);
        }
        Console.WriteLine($"  {name,9} {Topology.Named(name, gn).Length,6} {rest.AliveCount,6} {rest.ForbiddenCount,10}   {snap[0],6:0.000} / {snap[1],6:0.000} / {snap[2],6:0.000}");
    }
    Console.WriteLine("  alive is identical across all four -- the cut is topology-invariant. the geometry only");
    Console.WriteLine("  steers the dynamics: more bonds from the seed (star hub, complete) -> novelty born faster.");
    return;
}

// ---- run mode "regime": finite dynamics at each Q = J/gamma ----
// The same world at different ratios of restlessness to watching. Low Q: the watching wins (overdamped,
// novelty barely born and quickly drained -- near death). High Q: the restlessness wins (underdamped,
// novelty churns on and on). Clock, given the chain's N, owns its two hands and the geared angle between
// them (ClockHandLadderClaim); this run is not an F95 derivation.
if (args.Length > 0 && args[0] == "regime")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 4;
    const double gg = 0.5, dt = 0.05;
    const int ticks = 80;                            // to t = 4
    var rworld = new World();
    Console.WriteLine($"how alive at each regime Q = J/gamma (N={gn} chain, seed |0...01>, gamma={gg})");
    Console.WriteLine("  theta = the chain clock's angle, arctan(Q cos(pi/(N+1))) (arctan(sqrt(Q^2-1)) at N=2); * = below Q*(N),");
    Console.WriteLine("  the bound above which the hand is certified. low Q = the watching wins (overdamped, ~death);");
    Console.WriteLine("  high Q = the restlessness wins (underdamped, novelty churns on and on).");
    Console.WriteLine($"  {"Q",5} {"theta",7} {"peak nov",9} {"t@peak",7} {"late churn (t3-4)",17}");
    foreach (double q in new[] { 0.2, 0.5, 1.0, 2.0, 5.0, 20.0 })
    {
        double j = q * gg;
        var clk = new Clock(rworld, j, gg, gn);      // the chain clock: Takt 2 gamma, band edge, geared angle
        var rest = new Restless(rworld, gn, j, gg, Topology.Chain(gn));
        rest.Seed(1);
        double peak = 0, tpeak = 0, lateMin = double.MaxValue, lateMax = 0;
        for (int tick = 0; tick <= ticks; tick++)
        {
            double nov = rest.Novelty;
            if (nov > peak) { peak = nov; tpeak = rest.T; }
            if (tick >= ticks - 20) { lateMin = Math.Min(lateMin, nov); lateMax = Math.Max(lateMax, nov); }
            rest.Step(dt);
        }
        string held = clk.HandsHeld == true ? " " : "*";
        Console.WriteLine($"  {clk.Q,5:0.0} {clk.ThetaDeg,6:0.0}{held} {peak,9:0.000} {tpeak,7:0.00} {lateMax - lateMin,17:0.000}");
    }
    Console.WriteLine("  peak rises and t@peak falls, both monotonic -- more restlessness births more novelty, sooner.");
    Console.WriteLine("  late churn is ~0 below Q=1 (overdamped: a slow bump that just decays) and switches on above it");
    Console.WriteLine("  (underdamped: novelty oscillates). It is not monotonic at high Q -- the chain is multi-mode, so");
    Console.WriteLine("  the underdamped churn beats; a single scalar cannot hold it. The clean turn is Q=1, theta=45deg.");
    return;
}

// ---- run mode "seeds": play with the seed (how many excitations) ----
// The seed picks the joint-popcount block it lives in. Empty (p=0) and full (p=N) are frozen -- no
// excitation can hop, no novelty. Half-filling is the richest: the biggest block, the most life. Block
// size and peak novelty both peak at the middle and mirror p <-> N-p (the palindrome, in the seed).
if (args.Length > 0 && args[0] == "seeds")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 4;
    const double gj = 1.0, gg = 0.5, dt = 0.05;
    var sworld = new World();
    Console.WriteLine($"playing with the seed (how many excitations): N={gn} chain, J={gj}, gamma={gg}");
    Console.WriteLine("  the seed picks the block (p,p) it lives in. empty (p=0) and full (p=N) are frozen --");
    Console.WriteLine("  no excitation can hop, no novelty. half-filling is the richest (biggest block, most life).");
    Console.WriteLine($"  {"p (exc)",8} {"block C(N,p)^2",14} {"peak novelty",13}");
    for (int p = 0; p <= gn; p++)
    {
        int seed = (1 << p) - 1;                     // |0...0 1^p>, p excitations at one end
        var rest = new Restless(sworld, gn, gj, gg, Topology.Chain(gn));
        rest.Seed(seed);
        double peak = 0;
        for (int tick = 0; tick <= 40; tick++) { peak = Math.Max(peak, rest.Novelty); rest.Step(dt); }
        Console.WriteLine($"  {p,8} {rest.AliveCount,14} {peak,13:0.000}");
    }
    Console.WriteLine("  empty and full are frozen points (one cell, no life); the middle is where the world lives");
    Console.WriteLine("  most. block size and peak novelty both mirror p <-> N-p -- the palindrome, now in the seed.");
    return;
}

// ---- run mode "cone": the light-cone of a single excitation (the memory cut pays off) ----
// What was blocked before: large-N dynamics. The spectrum died at 4^N (N=8). Here the single excitation is
// stored on its block (N x N, not 4^N), so we watch it at an N the spectrum could never hold -- and a
// dynamical, spatial picture the static spectrum cannot show: the ballistic light-cone, decohered by the watching.
if (args.Length > 0 && args[0] == "cone")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 60;
    const double gj = 1.0, gg = 0.05, dt = 0.1;        // canonical gamma=0.05: ballistic, then decohering
    const int rows = 28, stepsPerRow = 4;
    var cworld = new World();
    var cone = new Cone(cworld, gn, gj, gg);
    cone.Seed(gn / 2);                                  // one excitation in the middle
    Console.WriteLine($"the light-cone of a single excitation (memory cut: N={gn} sites, rho is {gn}x{gn}, not 4^{gn})");
    Console.WriteLine($"  seed in the middle, J={gj}, gamma={gg}. ballistic spreading (v~2J), the watching decoheres the front.");
    Console.WriteLine("  each row a time, each column a site, density = excitation population (per-row scaled).");
    const string ramp = " .:-=+o*#";
    for (int row = 0; row < rows; row++)
    {
        double max = 1e-12;
        for (int a = 0; a < gn; a++) max = Math.Max(max, cone.Population(a));
        var sb = new System.Text.StringBuilder();
        for (int a = 0; a < gn; a++)
        {
            int lvl = (int)Math.Round(cone.Population(a) / max * (ramp.Length - 1));
            sb.Append(ramp[Math.Clamp(lvl, 0, ramp.Length - 1)]);
        }
        Console.WriteLine($"  t={cone.T,4:0.0} |{sb}|");
        for (int s = 0; s < stepsPerRow; s++) cone.Step(dt);
    }
    Console.WriteLine($"  the cone opens at ~2J. blocked before (4^{gn} is astronomical); trivial now ({gn}x{gn} = {gn * gn} cells).");
    return;
}

// ---- run mode "spread": the ballistic-to-diffusive crossover (mining the unblocked vista) ----
// The front spread sigma(t) = sqrt(sum_a (a-a0)^2 P(a)). Ballistic (sigma ~ v t, v~2J) until the coherence
// that carries it dies (~1/4gamma), then diffusive (sigma ~ sqrt(t)). The crossover length is L ~ J/2gamma =
// Q/2. Known transport physics (ENAQT); here it is a validation of the cut, measured at N the spectrum cannot reach.
if (args.Length > 0 && args[0] == "spread")
{
    int gn = args.Length > 1 ? int.Parse(args[1]) : 80;
    const double gj = 1.0, dt = 0.05;
    int[] marks = { 20, 40, 80, 160, 320 };            // t = 1, 2, 4, 8, 16
    var sworld = new World();
    Console.WriteLine($"the front spread sigma(t): ballistic (~t) until the coherence dies (~1/4gamma), then diffusive (~sqrt t)");
    Console.WriteLine($"  N={gn} chain, seed middle, J={gj}. doubling t: sigma x2 is ballistic, sigma x1.41 is diffusive.");
    Console.WriteLine($"  {"gamma",6} {"Q",5} {"L=Q/2",6}   sigma at t = 1 / 2 / 4 / 8 / 16");
    foreach (double g in new[] { 0.0, 0.05, 0.2 })
    {
        var cone = new Cone(sworld, gn, gj, g);
        int a0 = gn / 2;
        cone.Seed(a0);
        var sig = new List<double>();
        for (int s = 0; s <= marks[^1]; s++)
        {
            if (marks.Contains(s))
            {
                double m2 = 0;
                for (int a = 0; a < gn; a++) m2 += (a - a0) * (a - a0) * cone.Population(a);
                sig.Add(Math.Sqrt(m2));
            }
            cone.Step(dt);
        }
        string q = g > 0 ? (gj / g).ToString("0.0") : "inf";
        string l = g > 0 ? (gj / (2 * g)).ToString("0.0") : "inf";
        Console.WriteLine($"  {g,6:0.00} {q,5} {l,6}   {string.Join(" / ", sig.Select(x => x.ToString("00.0")))}");
    }
    Console.WriteLine("  gamma=0 (Q=inf): pure ballistic -- sigma keeps doubling as t doubles.");
    Console.WriteLine("  gamma>0: ballistic until sigma ~ L=Q/2, then the doubling collapses to ~1.41 -- diffusive. The");
    Console.WriteLine("  cut reproduces the known crossover, at N the spectrum could never hold. The wall is broken.");
    return;
}

// ---- run mode "walk decode": the walk-time step read backwards, beside the DefectDecoder's carrier ----
// Built 2026-10-30 beside experiments/dynamics/THE_DECODER_AND_THE_FRONT.md: the arrival-time letters of a site-0 seed,
// one per bond, are nested steps of full rank (several defects read back at once); on the whole population
// trajectory a carrier holding few modes (the bonding mode, the decoder's) reads anti-collinear, poorly conditioned
// letters and a localized carrier does not. (Before the plain `walk` mode, which would parse "decode" as N.)
if (args.Length > 1 && args[0] == "walk" && args[1] == "decode")
{
    const double dj = 1.0, dg = 0.05, ddt = 0.005;
    var dw = new World();
    var inv = System.Globalization.CultureInfo.InvariantCulture;
    Console.WriteLine($"the walk-time letters: seed site 0, J={dj}, gamma={dg} (Q=20), central difference at delta=+-0.02, dt={ddt}");
    var keep = new Dictionary<int, double[][]>();
    for (int n = 3; n <= 10; n++)
    {
        double tMax = 0.75 * n / dj + 3.0;
        var L = WalkTime.Letters(dw, n, dj, dg, seedSite: 0, dt: ddt, tMax: tMax);
        keep[n] = L;
        var worst = WalkTime.WorstSignedCos(L);
        Console.WriteLine(string.Format(inv, "  N={0,2}: worst signed cos {1:+0.000;-0.000} on bonds ({2},{3}), normalised smallest singular value {4:0.000}", n, worst.Cos, worst.A, worst.B, WalkTime.Conditioning(L)));
        if (n == 5)
            for (int b = 0; b < n - 1; b++)
                Console.WriteLine("        bond " + b + ": " + string.Join(" ", L[b].Skip(1).Select(x => (Math.Round(x, 3) == 0.0 ? 0.0 : x).ToString("+0.000;-0.000", inv))));
    }
    {
        int n = 5; double tMax = 0.75 * n / dj + 3.0;
        var clean = WalkTime.Reference(dw, n, dj, dg, seedSite: 0, dt: ddt, tMax: tMax);
        foreach (var (bond, delta) in new[] { (3, -0.02), (1, +0.02) })
        {
            var deltas = new double[n - 1]; deltas[bond] = delta;
            var r = WalkTime.DecodeOne(keep[n], WalkTime.Profile(dw, n, dj, dg, deltas, clean, 0, ddt, tMax));
            Console.WriteLine(string.Format(inv, "  the decoder's confuser at N=5, bond {0} at {1:+0.00;-0.00}: read bond {2} at {3:+0.0000;-0.0000}, runner-up bond {4}, residual ratio {5:0}",
                bond, delta, r.Bond, r.Strength, r.RunnerUp, r.Ratio));
        }
    }
    var rng = new Random(20261030);
    foreach (int n in new[] { 5, 8 })
    {
        double tMax = 0.75 * n / dj + 3.0;
        var clean = WalkTime.Reference(dw, n, dj, dg, seedSite: 0, dt: ddt, tMax: tMax);
        for (int trial = 0; trial < 2; trial++)
        {
            var truth = Enumerable.Range(0, n - 1).Select(_ => 0.04 * rng.NextDouble() - 0.02).ToArray();
            var x = WalkTime.Decode(keep[n], WalkTime.Profile(dw, n, dj, dg, truth, clean, 0, ddt, tMax));
            double err = truth.Zip(x, (a, b) => Math.Abs(a - b)).Max();
            var halfTruth = truth.Select(v => v / 2).ToArray();
            var xh = WalkTime.Decode(keep[n], WalkTime.Profile(dw, n, dj, dg, halfTruth, clean, 0, ddt, tMax));
            double errHalf = halfTruth.Zip(xh, (a, b) => Math.Abs(a - b)).Max();
            Console.WriteLine(string.Format(inv, "  every bond at once, N={0}: truth {1}", n, string.Join(" ", truth.Select(v => v.ToString("+0.0000;-0.0000", inv)))));
            Console.WriteLine(string.Format(inv, "                         read {0}   (largest error {1:0.00000}; every delta halved: {2:0.00000}, ratio {3:0.000}; the step law's second order predicts 1/4)", string.Join(" ", x.Select(v => v.ToString("+0.0000;-0.0000", inv))), err, errHalf, errHalf / err));
        }
    }
    Console.WriteLine("the same observable, the whole population trajectory (t = 0.25 .. 20, every site), per carrier (the centre site at odd N only):");
    for (int n = 5; n <= 9; n++)
    {
        double[] Site(int s) { var v = new double[n]; v[s] = 1.0; return v; }
        double[] Sum(double[] a, double[] b) { var v = a.Zip(b, (x, y) => (x + y) / Math.Sqrt(2)).ToArray(); return v; }
        var carriers = new List<(string Name, (double, double[])[] Rho)>
        {
            ("bonding mode psi1 (stationary, mirror-even)", new[] { (1.0, WalkTime.Mode(n, 1)) }),
            ("mode psi2 (stationary, mirror-even rho)", new[] { (1.0, WalkTime.Mode(n, 2)) }),
            ("(psi1 + psi2)/sqrt2 (moving, mirror-broken)", new[] { (1.0, Sum(WalkTime.Mode(n, 1), WalkTime.Mode(n, 2))) }),
            ("end pair (|0> + |N-1>)/sqrt2 (mirror-even)", new[] { (1.0, Sum(Site(0), Site(n - 1))) }),
            ("end mixture (|0><0| + |N-1><N-1|)/2 (mirror-even)", new[] { (0.5, Site(0)), (0.5, Site(n - 1)) }),
            ("site 0 (mirror-broken)", new[] { (1.0, Site(0)) }),
        };
        if (n % 2 == 1) carriers.Insert(5, ("centre site (mirror-even)", new[] { (1.0, Site(n / 2)) }));
        foreach (var (name, rho) in carriers)
        {
            var letters = WalkTime.TrajectoryLetters(dw, n, dj, dg, rho, dt: 0.01, sample: 0.25, tMax: 20.0);
            var worst = WalkTime.WorstSignedCos(letters);
            Console.WriteLine(string.Format(inv, "  N={0}  {1,-52} worst signed cos {2:+0.000;-0.000} ({3},{4}), normalised smallest singular value {5:0.000}", n, name, worst.Cos, worst.A, worst.B, WalkTime.Conditioning(letters)));
        }
    }
    Console.WriteLine("at equal cost: the per-shot Fisher matrix of the Z-position readout, every bond's delta (smallest eigenvalue)");
    {
        double[] sched = { 2, 4, 6, 8, 10, 12, 15, 18, 24, 30 };
        foreach (double fdt in new[] { 0.5, 0.25, 0.125 })
        {
            var f = WalkTime.PositionFisher(dw, 7, 0.075, 0.05, new[] { (1.0, WalkTime.Mode(7, 1)) }, sched, fdt);
            var tot = new double[6, 6];
            for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) tot[a, b] = f[a, b] * sched.Length * 1e5 / (0.075 * 0.075);
            Console.WriteLine(string.Format(inv, "  the bond/seat handshake (N=7, Q=1.5, its schedule, 1e5 shots per time, additive units), dt={0}: {1:0.0000} (exact route 190443.2487)", fdt, WalkTime.MinEigenvalue(tot)));
        }
    }
    for (int n = 5; n <= 9; n += 2)
    {
        double[] Site(int s) { var v = new double[n]; v[s] = 1.0; return v; }
        var times = Enumerable.Range(1, 60).Select(k => 20.0 * k / 60).ToArray();
        double L(double[] wave) => WalkTime.MinEigenvalue(WalkTime.PositionFisher(dw, n, dj, dg, new[] { (1.0, wave) }, times, dt: 1.0 / 30));
        double b1 = L(WalkTime.Mode(n, 1)), s0 = L(Site(0)), sc = L(Site(n / 2));
        Console.WriteLine(string.Format(inv, "  Q=20, N={0}, 60 equal-split times on (0, 1/gamma]: bonding mode {1:0.0000e+00}, site 0 {2:0.0000e+00} ({3:0.0}x), centre site {4:0.0000e+00} ({5:0.0}x)", n, b1, s0, s0 / b1, sc, sc / b1));
    }
    return;
}

// ---- run mode "walk": the walk-time step of a coupling defect (distance is t, locally additive) ----
// Adopted 2026-07-13 from experiments/dynamics/COUPLING_DEFECT_WALK_TIME_STEP.md: deform one bond to J' = J(1+delta)
// and the front's arrival-time profile is a step -- zero upstream, near -delta/(2J) downstream. The one bond's
// walk-time is the only summand that changes; the front pays the bond's local walk-time and nothing else.
// At the tested weak-watching point gamma=0.05, J=1, N=60 (Q=20), the step survives while the
// amplitude decays. Beyond the arrival-dose fence the front crosses into a diffusive regime.
if (args.Length > 0 && args[0] == "walk")
{
    int wn = args.Length > 1 ? int.Parse(args[1]) : 60;
    double wdelta = args.Length > 2 ? double.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture) : 0.10;
    const double wj = 1.0, wdt = 0.02;
    double wtMax = 0.6 * wn / wj;
    (int a, int b) wbond = (wn / 2 - 1, wn / 2);
    var wworld = new World();
    Console.WriteLine($"the walk-time step: one defect bond J' = J(1+delta), delta={wdelta}, bond {wbond} on an N={wn} chain");
    Console.WriteLine($"  seed site 0, J={wj}. arrival = first crossing of 0.2 x the site's own defect-free peak.");
    Console.WriteLine($"  first-order metric step -delta/(2J) = {-wdelta / (2 * wj):+0.0000;-0.0000}");
    foreach (double g in new[] { 0.0, 0.05 })
    {
        var clean = WalkTime.Reference(wworld, wn, wj, g, seedSite: 0, dt: wdt, tMax: wtMax);
        var prof = WalkTime.Profile(wworld, wn, wj, g, wbond, wdelta, clean, seedSite: 0, dt: wdt, tMax: wtMax);
        double up = 0; for (int i = 2; i < wbond.a - 2; i++) if (!double.IsNaN(prof[i])) up = Math.Max(up, Math.Abs(prof[i]));
        double plateau = WalkTime.Mean(prof, wbond.b + 10, Math.Min(wn - 5, wbond.b + 25));   // N=60: sites 40-55, the committed window
        Console.WriteLine($"  gamma={g:0.00}: upstream max |dt| = {up:0.0000}, downstream plateau = {plateau:+0.0000;-0.0000}");
        var sb = new System.Text.StringBuilder("    profile  ");
        for (int i = 2; i < wn - 2; i += Math.Max(1, wn / 48))
            sb.Append(double.IsNaN(prof[i]) ? '?' : Math.Abs(prof[i]) < 0.01 ? '_' : prof[i] < 0 ? 'v' : '^');
        Console.WriteLine(sb.ToString() + "   (_ flat, v advanced, ^ delayed, ? never crossed)");
    }
    Console.WriteLine("  at the measured N=60 weak-watching point, the downstream step is near-flat over the sampled window.");
    Console.WriteLine("  first-order ballistic reading: distance is t, and one defect edits a bond's walk-time contribution.");
    return;
}

// ---- run mode "warble": the cracked ring read in time (the wrap-bond crack as a beat) ----
// Built 2026-08-31 beside experiments/dynamics/THE_CRACKED_BELL.md: crack the wrap bond to J' = J(1-delta) and
// every m <-> N-m pair splits by the same 4*delta*J/N to first order (flat in mode space at that order). A launched
// traveling wave fully reverses at T_rev ~ pi*N/(4*delta*J): the walk-time step's discarded O(delta)
// reflection, resonantly accumulated. On this (1,1) block the watching DRESSES the clock (the zero
// crossing advances; the dephasing-free diagonal feeds the current back over the naive envelope);
// the (0,1) block of the same crack keeps its zero crossings exactly gamma-free.
if (args.Length > 0 && args[0] == "warble")
{
    int bn = args.Length > 1 ? int.Parse(args[1]) : 8;
    double bdelta = args.Length > 2 ? double.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture) : 0.15;
    const double bj = 1.0, bdt = 0.02;
    int bm = 1;
    double bT = 1.4 * Math.PI * bn / (4 * bdelta * bj);
    var bworld = new World();
    Console.WriteLine($"the warble: ring N={bn}, wrap bond cracked to J(1-delta), delta={bdelta}, seed = traveling wave m={bm}");
    Console.WriteLine($"  first order: pair split 4*delta*J/N = {4 * bdelta * bj / bn:0.000000}, T_zero = {Math.PI * bn / (8 * bdelta * bj):0.00}, T_rev = {Math.PI * bn / (4 * bdelta * bj):0.00}");
    Console.WriteLine($"  circulation R(t) = I(t)/I(0): 1 launched sense, -1 fully reversed.");
    foreach (double g in new[] { 0.0, 0.01, 0.05 })
    {
        var series = Warble.CurrentSeries(bworld, bn, bj, g, bm, bdelta, bdt, bT);
        double tz = Warble.ZeroCrossing(series, bdt);
        double depth = Warble.ReversalDepth(series, out int kRev);
        Console.WriteLine($"  gamma={g:0.00}: T_zero = {tz:0.00}, deepest R = {depth:+0.0000;-0.0000} at t = {kRev * bdt:0.00}" +
                          (g > 0 ? $"  (naive envelope e^(-4*gamma*t) there: {Math.Exp(-4 * g * kRev * bdt):0.0000})" : ""));
        var sb = new System.Text.StringBuilder("    R(t)  ");
        for (int k = 0; k < series.Length; k += Math.Max(1, series.Length / 60))
        {
            double r = series[k] / series[0];
            sb.Append(r > 0.5 ? '>' : r < -0.5 ? '<' : Math.Abs(r) <= 0.1 ? 'o' : '.');
        }
        Console.WriteLine(sb.ToString() + "   (> launched sense, < reversed, o dead)");
    }
    var bctl = Warble.CurrentSeries(bworld, bn, bj, 0.0, bm, 0.0, bdt, bT);
    double bdrift = 0;
    for (int k = 0; k < bctl.Length; k++) bdrift = Math.Max(bdrift, Math.Abs(bctl[k] / bctl[0] - 1.0));
    Console.WriteLine($"  control delta=0: max |R-1| = {bdrift:0.0e+0} -- no crack, no warble.");
    Console.WriteLine("  to first order in delta, every pair splits by the same 4*delta*J/N; Crack resolves finite-delta corrections.");
    Console.WriteLine("  the clock here is gamma-dressed (this is the (1,1) block; on the (0,1) block the zeros of the same crack are gamma-free):");
    Console.WriteLine("  the slow clock gives the watching time to dress it -- the fast walk-time step never did.");
    return;
}

// ---- run mode "crack": the ring's wrap bond detuned to u*J, SOLVED rather than sampled ----
// Built 2026-09-01 beside experiments/dynamics/THE_CRACKED_BELL.md section E (registry F160). Warble propagates
// the crack and reads a beat; this one never propagates anything and never calls an eigensolver. The
// whole spectrum is the zero set of one curve, and the curve is the characteristic polynomial
// U_N(x/2) - u^2 U_{N-2}(x/2) - 2u met against the matrix over the INTEGERS. Its two ends are the two
// combs the parent owns (u = 1 the ring's 2*pi*m/N, u = 0 the open chain's pi*m/(N+1), F2b); past u = 1
// levels LEAVE the band, and how many is a law with a parity in it, read by Descartes' rule, no root.
if (args.Length > 0 && args[0] == "crack")
{
    int kn = args.Length > 1 ? int.Parse(args[1], System.Globalization.CultureInfo.InvariantCulture) : 12;
    long kp, kq;
    if (args.Length > 2 && args[2].Contains('/'))
    {   // an exact rational, p/q
        var parts = args[2].Split('/');
        kp = long.Parse(parts[0], System.Globalization.CultureInfo.InvariantCulture); kq = long.Parse(parts[1], System.Globalization.CultureInfo.InvariantCulture);
    }
    else
    {   // a decimal, read to five places: u = 1.000001 is the perfect ring here and u = 1e-6 is the OPEN CHAIN (the
        // other end of the road, a different graph); write 1000001/1000000 or 1/1000000 for those
        double ku = args.Length > 2 ? double.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture) : 0.9;
        kq = 100000;
        if (!(ku >= 0) || ku * kq > 9e18) { Console.WriteLine($"u = {ku} is outside what the decimal path reads (0 <= u <= 9e13); write it as p/q"); return; }
        kp = (long)Math.Round(ku * kq);
    }
    var kcomb = new Cyclotomy();
    var kcrack = new Crack(kcomb, kn, kp, kq);
    Console.WriteLine($"the crack: ring N={kn}, wrap bond detuned to u*J, u = {kcrack.UNum}/{kcrack.UDen} = {kcrack.U} (u<1 weakens, the crack; u>1 strengthens, the walk-time knob; a decimal u is read to five places, so 1.000001 is the ring and 1e-6 the open chain here, p/q is exact)");
    Console.WriteLine("  source experiments/dynamics/THE_CRACKED_BELL.md section E, registry F160; gate simulations/dynamics/cracked_bell_gate.py stage E");
    Console.WriteLine("  G(k) = (1-u^2) sin(Nk) cos k + [(1+u^2) cos(Nk) - 2u] sin k = sin((N+1)k) - u^2 sin((N-1)k) - 2u sin k;  E = 2J cos k");
    Console.WriteLine("  det(x I - H) = U_N(x/2) - u^2 U_{N-2}(x/2) - 2u  (Chebyshev U, x = 2 cos k): the identity met EXACTLY, integer coefficients");
    Console.WriteLine();
    // (a) the identity, exactly, at this N (the exact route is N^4 loop iterations, N^3 big-integer products: run here to N = 40,
    // CrackTests run it to N = 21; past that the modular route on the next line is the check)
    if (kn <= 40)
    {
        var kres = kcrack.IdentityResidual();
        Console.WriteLine($"  the identity at N={kn}: matrix route (Faddeev-LeVerrier over Z) minus Chebyshev route, {kn + 1} coefficients, max |residual| = {kres.Max(System.Numerics.BigInteger.Abs)}  (0 = exact)");
    }
    else
        Console.WriteLine($"  the identity at N={kn}: the exact N^4-iteration route is not run past N = 40 here (CrackTests run it to N = 21); the modular route below is the check");
    Console.WriteLine($"  mod two primes at N+1 points (the past-the-wall route): mismatches = {kcrack.IdentityMismatchesModTwoPrimes()}");
    // (b) the levels off the curve, and the pairs; the READING can refuse (a scan too coarse for a near-double
    // pair), and then says so while the counts stand
    double[] klev;
    try { klev = kcrack.Levels(); }
    catch (InvalidOperationException ex)
    {
        Console.WriteLine($"  the reading is refused here: {ex.Message}");
        Console.WriteLine($"  the counts stand: departures = {kcrack.Departures}, on the edge = {kcrack.EdgeLevels()}");
        klev = Array.Empty<double>();
    }
    if (klev.Length > 0)
    {
        Console.WriteLine($"  levels off the curve (units of J), {klev.Length} of them, departures = {kcrack.Departures}, on the edge = {kcrack.EdgeLevels()}:");
        Console.WriteLine("    " + string.Join(" ", klev.Select(e => e.ToString("0.000000").PadLeft(9))));
    }
    if (klev.Length > 0 && kcrack.UNum < kcrack.UDen)
    {
        double kdelta = 1.0 - kcrack.U;
        Console.WriteLine($"  the pairs m <-> N-m, split read off the curve against the flat law 4*delta*J/N = {4 * kdelta / kn:0.000000} and its next order (F160 c_m)" + (kdelta > 0.2 ? " (c_m is the delta -> 0 form; at this delta it is out of scope and its column is omitted):" : ":"));
        for (int m = 1; 2 * m < kn; m++)
        {
            double law = (4 * kdelta / kn) * (1 + kdelta * Formulas.F160_SplitCorrection(kn, m));
            try
            {
                double s = kcrack.SplitOfPair(m);
                Console.WriteLine(kdelta > 0.2
                    ? $"    m={m,2}: split {s:0.000000}  flat {4 * kdelta / kn:0.000000}"
                    : $"    m={m,2}: split {s:0.000000}  flat {4 * kdelta / kn:0.000000}  with c_m {law:0.000000}  (c_m = {Formulas.F160_SplitCorrection(kn, m):+0.0000;-0.0000})");
            }
            catch (InvalidOperationException)
            {
                Console.WriteLine($"    m={m,2}: the crack is too deep for the pair reading (the two levels nearest E_m are not an isolated straddling pair); the displayed levels are numerical readings of the exact curve");
            }
        }
    }
    Console.WriteLine();
    // (c) the two ends, as the parent's combs
    Console.WriteLine("  the two ends of the road are the parent's combs (Cyclotomy.Own), evaluated:");
    Console.WriteLine($"    u=1 ring  : {string.Join(" ", new Crack(kcomb, kn, 1).Levels().Select(e => e.ToString("0.0000").PadLeft(7)))}");
    Console.WriteLine($"    u=0 chain : {string.Join(" ", new Crack(kcomb, kn, 0).Levels().Select(e => e.ToString("0.0000").PadLeft(7)))}  (F2b)");
    Console.WriteLine();
    // (d) the departure table, the parity law straddled at the odd threshold
    Console.WriteLine("  DEPARTURES past u = 1 (Descartes on the exact polynomial, no root; this table and the past-the-wall rows");
    Console.WriteLine("  below are fixed and do not follow the N given): even N sheds two at every u > 1; odd N");
    Console.WriteLine("  sheds one until u = (N+1)/(N-1), where the second sits ON the edge (P(-2) = 0 exactly), and two beyond");
    Console.WriteLine("  (a trailing e marks a level ON the bottom edge, P(-2) = 0: at u = 1 for even N, at the threshold for odd N):");
    Console.WriteLine($"  {"N",4} {"u=1",5} {"1+1e-9",7} {"thr-",6} {"thr",6} {"thr+",6} {"u=4",5}   threshold (N+1)/(N-1)");
    foreach (int n in new[] { 5, 6, 7, 8, 9, 12, 15, 25, 41 })
    {
        string Cell(long p, long q) { var c = new Crack(kcomb, n, p, q); var (_, b) = c.OnTheEdge(); return $"{c.Departures}{(b ? "e" : " ")}"; }
        if (n % 2 == 1)
        {
            var (tn, td) = Crack.OddThreshold(n);
            Console.WriteLine($"  {n,4} {Cell(1, 1),5} {Cell(1000000001, 1000000000),7} {Cell(1000 * tn - td, 1000 * td),6} {Cell(tn, td),6} {Cell(1000 * tn + td, 1000 * td),6} {Cell(4, 1),5}   {tn}/{td}");
        }
        else
            Console.WriteLine($"  {n,4} {Cell(1, 1),5} {Cell(1000000001, 1000000000),7} {"-",6} {"-",6} {"-",6} {Cell(4, 1),5}   none: the prefactor (1-u) vanishes at u = 1");
    }
    Console.WriteLine();
    // (e) past the wall
    Console.WriteLine("  PAST THE WALL. The polynomial is degree N, never 4^N, and the identity is checked mod two primes at N+1");
    Console.WriteLine("  points by a bordered elimination, so the count walks where the spectrum died at N = 8 (these rows build the");
    Console.WriteLine("  degree-1001 integer polynomial, a few seconds, and do not follow the N given):");
    foreach (int n in new[] { 50, 200, 1001 })
    {
        var c = new Crack(kcomb, n, 7, 5);
        var c2 = new Crack(kcomb, n, 3, 4);
        Console.WriteLine($"    N={n,5}: u=7/5 mismatches {c.IdentityMismatchesModTwoPrimes()}, departures {c.Departures} (law {c.LawCount});  u=3/4 mismatches {c2.IdentityMismatchesModTwoPrimes()}, departures {c2.Departures}");
    }
    Console.WriteLine();
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. Its parent is the CYCLOTOMY, not the frame and not the Warble: u is a boundary");
    Console.WriteLine("  condition and its two ends are exactly the two combs the Cyclotomy owns; this object owns the ROAD");
    Console.WriteLine("  between them and neither end. Cyclotomy has no parent, so the frame does NOT arrive here: the first");
    Console.WriteLine("  object whose inherited bucket is non-empty and has no x/y/z in it (Cyclotomy inherits nothing at all).");
    Console.WriteLine("  No time is owned here either (the beat and its zero-crossing readings are Warble's; gamma is not in G).");
    Console.WriteLine($"    own       (left) : {string.Join(", ", kcrack.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join("; ", kcrack.Inherited)}");
    return;
}

// ---- run mode "endcount f138 m0 m1 m2 [out.csv] [topology]": F138's own three-site grid, read exactly ----
// docs/ANALYTICAL_FORMULAS.md F138 (b): the full bond XX + YY + ZZ (weight 100 per letter) on three sites,
// per site one dephasing letter or none and a field along +-X, +-Y, +-Z or none, 28^3 = 21,952 rows, the 343
// with no jump skipped (21,609 read),
// field magnitudes m0, m1, m2 (in hundredths; the committed tuple is 30 22 41, the coincident one 30 22 30).
// Per row the end count's reading, the colouring if any, the lifted far element if any, and the number
// of symmetries of (H, jumps) that move sites.
if (args.Length > 1 && args[0] == "endcount" && args[1] == "f138")
{
    if (args.Length < 5)
    {
        Console.WriteLine("endcount f138 m0 m1 m2 [out.csv] [chain|complete]: three field magnitudes in hundredths, e.g. 30 22 30");
        return;
    }
    var fmag = new[] { long.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture),
                       long.Parse(args[3], System.Globalization.CultureInfo.InvariantCulture),
                       long.Parse(args[4], System.Globalization.CultureInfo.InvariantCulture) };
    string fout = args.Length > 5 ? args[5] : "endcount_f138.csv";
    string ftopo = args.Length > 6 ? args[6] : "chain";
    var fedges = ftopo == "complete" ? new[] { (0, 1), (1, 2), (0, 2) } : new[] { (0, 1), (1, 2) };
    var fworld = new World();
    var fields = new (char Letter, int Sign)[] { ('.', 0), ('X', 1), ('X', -1), ('Y', 1), ('Y', -1), ('Z', 1), ('Z', -1) };
    string FPut(int site, char letter) { var c = "III".ToCharArray(); c[site] = letter; return new string(c); }
    var fbonds = fedges.SelectMany(e => "XYZ".Select(p =>
    {
        var c = "III".ToCharArray(); c[e.Item1] = p; c[e.Item2] = p;
        return (new string(c), 100L);
    })).ToList();
    var ftally = new SortedDictionary<string, int>();
    using (var w = new StreamWriter(fout))
    {
        w.WriteLine("deph,field,near_up,far_up,reading,colouring,element,site_moving,explained");
        foreach (var d0 in ".XYZ") foreach (var d1 in ".XYZ") foreach (var d2 in ".XYZ")
        {
            string deph = $"{d0}{d1}{d2}";
            var jumps = Enumerable.Range(0, 3).Where(l => deph[l] != '.').Select(l => FPut(l, deph[l])).ToList();
            if (jumps.Count == 0) continue;
            foreach (var f0 in fields) foreach (var f1 in fields) foreach (var f2 in fields)
            {
                var fs = new[] { f0, f1, f2 };
                var h = fbonds.Concat(Enumerable.Range(0, 3).Where(l => fs[l].Letter != '.')
                    .Select(l => (FPut(l, fs[l].Letter), fs[l].Sign * fmag[l]))).ToList();
                var e = new EndCount(fworld, 3, h, jumps);
                var up = e.UpperCounts();
                var reading = e.Verdict();
                string colouring = string.Join(" ", e.Colourings().Select(c => c.ToString(3)));
                string element = reading == EndCount.Reading.PalindromeByElement && e.CertifyingFarElement() is { } fe
                    ? string.Join(" ", fe.Element.Select(t => $"{(t.Coefficient > 0 ? "+" : "")}{t.Coefficient}{t.Letters}")) : "";
                int moving = EndCount.IsPalindrome(reading) ? e.Symmetries().Count(g => g.MovesSites) : -1;
                string field = string.Concat(fs.Select(f => f.Letter == '.' ? "." : (f.Sign > 0 ? "+" : "-") + f.Letter));
                string explained = EndCount.IsPalindrome(reading) ? (e.Explanation() ?? "NEITHER") : "";
                if (explained.Length > 0) ftally["  explained: " + explained] = ftally.TryGetValue("  explained: " + explained, out int tx) ? tx + 1 : 1;
                w.WriteLine($"{deph},{field},{up.Near},{up.Far},{reading},{colouring},{element},{moving},{explained}");
                string key = reading + (EndCount.IsPalindrome(reading) && colouring.Length == 0 ? " (no colouring)" : "");
                ftally[key] = ftally.TryGetValue(key, out int t0) ? t0 + 1 : 1;
            }
        }
    }
    Console.WriteLine($"F138's grid, {ftopo}, magnitudes {string.Join(" ", fmag)} -> {fout}");
    foreach (var (k, v) in ftally) Console.WriteLine($"  {k,-40} {v}");
    return;
}

// ---- run mode "endcount sweep N topology [out.csv] [options]": the end count driven over a whole family ----
// Every pattern of one dephasing letter (or none) per site and one field letter (or none) per site on
// a graph, by default the Heisenberg family of the main repo's twoend / twoendstrings witnesses (bonds 10
// on XX, YY, ZZ, fields 3), otherwise the bond letters and magnitudes the options name: per row the counts, both bounds, the reading, the firing word and, on a row
// read PalindromeByElement, the far element read (CertifyingFarElement). near_lo and far_lo are the single-string lower bounds
// only; a row read exactly by lifted vectors (PalindromeByCount) or by the grammar's element (PalindromeByGrammar) can
// show them below the upper bounds.
// Rows are written as they are read. With
// "dephased" only the patterns that dephase every site are read (3^N of the 4^N - 1), whose spans have
// 2^N strings; a site left undephased doubles a span, which is where the cost sits past N = 4.
if (args.Length > 1 && args[0] == "endcount" && args[1] == "sweep")
{
    int sn = args.Length > 2 ? int.Parse(args[2], System.Globalization.CultureInfo.InvariantCulture) : 3;
    string stopo = args.Length > 3 ? args[3] : "chain";
    string sout = args.Length > 4 ? args[4] : $"endcount_sweep_N{sn}_{stopo}.csv";
    // options after the output path, in any order:
    //   "dephased"          only the patterns that dephase every site
    //   "free=k"            only the patterns that leave exactly k sites undephased
    //   "bonds=ZZ|XY|XYZ"   the letters every bond carries (default XYZ, the Heisenberg family)
    //   "weight=w"          the bond weight per letter (default 10)
    //   "mags=m0,m1,..."    one field magnitude per site (default 3 on every site); the anticommuting-sum
    //                       census of the colouring page is weight=100 mags=30,22,41,17
    string[] optionKeys = { "free=", "bonds=", "weight=", "mags=" };
    if (args.Length > 4 && (optionKeys.Any(k => args[4].StartsWith(k)) || args[4] == "dephased"
                            || (args[4].Contains('=') && !args[4].EndsWith(".csv", StringComparison.OrdinalIgnoreCase))))
        throw new ArgumentException($"endcount sweep N topology [out.csv] [options]: the fifth argument is the output path, got the option {args[4]}");
    var sopts = args.Skip(5).ToList();
    foreach (var o in sopts)
        if (o != "dephased" && !optionKeys.Any(k => o.StartsWith(k)))
            throw new ArgumentException($"endcount sweep: unknown option {o} (dephased, free=k, bonds=, weight=, mags=)");
    string? Opt(string key) => sopts.FirstOrDefault(o => o.StartsWith(key + "="))?[(key.Length + 1)..];
    bool everySite = sopts.Contains("dephased");
    int freeSites = Opt("free") is { } fk ? int.Parse(fk, System.Globalization.CultureInfo.InvariantCulture) : -1;
    string bondLetters = Opt("bonds") ?? "XYZ";
    long bondWeight = Opt("weight") is { } bw ? long.Parse(bw, System.Globalization.CultureInfo.InvariantCulture) : 10L;
    long[] mags = Opt("mags") is { } ms
        ? ms.Split(',').Select(m => long.Parse(m, System.Globalization.CultureInfo.InvariantCulture)).ToArray()
        : Enumerable.Repeat(3L, sn).ToArray();
    if (mags.Length != sn) throw new ArgumentException($"mags needs {sn} magnitudes, got {mags.Length}");
    if (bondLetters.Length == 0 || bondLetters.Any(c => !"XYZ".Contains(c))) throw new ArgumentException($"bonds takes letters from XYZ, got {bondLetters}");
    (int, int)[] sedges = stopo switch
    {
        "chain" => Enumerable.Range(0, sn - 1).Select(i => (i, i + 1)).ToArray(),
        "ring" => Enumerable.Range(0, sn).Select(i => (i, (i + 1) % sn)).ToArray(),
        "star" => Enumerable.Range(1, sn - 1).Select(i => (0, i)).ToArray(),
        "complete" => (from a in Enumerable.Range(0, sn) from b in Enumerable.Range(a + 1, sn - a - 1) select (a, b)).ToArray(),
        _ => throw new ArgumentException($"topology chain, ring, star or complete; got {stopo}"),
    };
    var sworld = new World();
    const string Alphabet = ".XYZ";
    string Pattern(int code) => new(Enumerable.Range(0, sn).Select(l => Alphabet[(code >> (2 * l)) & 3]).ToArray());
    string Put(int site, char letter) { var c = Enumerable.Repeat('I', sn).ToArray(); c[site] = letter; return new string(c); }
    var bonds = sedges.SelectMany(e => bondLetters.Select(p =>
    {
        var c = Enumerable.Repeat('I', sn).ToArray(); c[e.Item1] = p; c[e.Item2] = p;
        return (new string(c), bondWeight);
    })).ToList();
    var tally = new SortedDictionary<string, int>();
    int rowsDone = 0;
    var clock = System.Diagnostics.Stopwatch.StartNew();
    using (var w = new StreamWriter(sout))
    {
        w.WriteLine("n,topology,deph,field,dark,lit,near_up,far_up,near_lo,far_lo,reading,word,trace_re,trace_im,element,word3,symmetries,site_moving,explained");
        for (int dc = 1; dc < 1 << (2 * sn); dc++)
        {
            string deph = Pattern(dc);
            if (everySite && deph.Contains('.')) continue;
            if (freeSites >= 0 && deph.Count(c => c == '.') != freeSites) continue;
            var jumps = Enumerable.Range(0, sn).Where(l => deph[l] != '.').Select(l => Put(l, deph[l])).ToList();
            // the rows of one dephasing pattern are independent: read in parallel, written in order
            int fields = 1 << (2 * sn);
            var lines = new string[fields];
            var keys = new List<string>[fields];
            Parallel.For(0, fields, fc =>
            {
                var rowKeys = new List<string>();
                string field = Pattern(fc);
                var h = bonds.Concat(Enumerable.Range(0, sn).Where(l => field[l] != '.').Select(l => (Put(l, field[l]), mags[l]))).ToList();
                var e = new EndCount(sworld, sn, h, jumps);
                var up = e.UpperCounts();
                var lo = e.LowerCounts();
                var reading = e.Verdict();
                var word = reading == EndCount.Reading.BrokenByWord ? e.Word() : null;
                string element = "";
                // on a rank-read break or an undecided row, the three-jump words are asked too: an exact certificate the
                // one-jump budget misses
                var word3 = reading is EndCount.Reading.BrokenByRank or EndCount.Reading.Undecided ? e.Word(maxJumps: 3) : null;
                // the symmetry columns are written up to N = 4; the explanation above enumerates the symmetries
                // of the palindromic rows at any N the sweep takes (EndCount.Symmetries stops at N = 8)
                string symCount = "", symMoving = "";
                // what explains a palindrome: a colouring, the far element of a symmetry, or neither
                string explained = EndCount.IsPalindrome(reading) ? (e.Explanation() ?? "NEITHER") : "";
                if (explained.Length > 0) rowKeys.Add("  explained: " + explained);
                if (sn <= 4)
                {
                    var syms = e.Symmetries();
                    symCount = syms.Count.ToString(System.Globalization.CultureInfo.InvariantCulture);
                    symMoving = syms.Count(g => g.MovesSites).ToString(System.Globalization.CultureInfo.InvariantCulture);
                }
                if (reading == EndCount.Reading.PalindromeByElement && e.CertifyingFarElement() is { } fe)
                    element = string.Join(" ", fe.Element.Select(t => $"{(t.Coefficient > 0 ? "+" : "")}{t.Coefficient}{t.Letters}"));
                lines[fc] = $"{sn},{stopo},{deph},{field},{e.DarkStrings().Count},{e.LitStrings().Count},{up.Near},{up.Far},{lo.Near},{lo.Far},{reading},{word?.Word ?? ""},{word?.TraceRe ?? 0},{word?.TraceIm ?? 0},{element},{word3?.Word ?? ""},{symCount},{symMoving},{explained}";
                rowKeys.Add(reading.ToString());
                if (word3 is not null) rowKeys.Add($"  of the {reading} rows, by 3-jump word");
                keys[fc] = rowKeys;
            });
            for (int fc = 0; fc < fields; fc++)
            {
                w.WriteLine(lines[fc]);
                foreach (var k in keys[fc]) tally[k] = tally.TryGetValue(k, out int t0) ? t0 + 1 : 1;
                rowsDone++;
            }
            w.Flush();
        }
    }
    Console.WriteLine($"endcount sweep: N = {sn}, {stopo}, bonds {bondLetters} at {bondWeight}, fields {string.Join(",", mags)}, {rowsDone} rows in {clock.Elapsed.TotalSeconds:0.0} s -> {sout}");
    foreach (var (k, v) in tally) Console.WriteLine($"  {k,-20} {v}");
    return;
}

// ---- run mode "endcount read N BONDS RATES [JUMP [STRINGS]]" or @FILE: a setting of one's own ----
// The setting line, read by EndCountOfLine as carrier reads it (Pauli jumps, Z by default, nonnegative rates, a jump at
// rate zero no jump). Per line: the jumps as strings with c = 2·sigma, the sizes of the two spans, the two ends' bounds
// and the reading, by Verdict with its default word budget, the one the sextant's decision asks; then, for four of the
// readings, their certificate: the colourings, the odd word with its trace, a far element with its square, or the
// grammar's element with its kind and its square, or that its matrix has full rank modulo a prime. Everything
// is read before anything is printed, so a refused line prints nothing on the output stream; a span past the cap and a
// coefficient past the integer ceiling, 2^62 after the terms on one string are summed, are refused like a malformed
// line, on the error stream with the exit code 2, and any other InvalidOperationException, the sign of a broken
// invariant, is left to stop the run.
if (args.Length > 1 && args[0] == "endcount" && args[1] == "read")
{
    var erWorld = new World();
    foreach (var p in SettingLines(args, 2))
    {
        string text = string.Join(" ", p);
        try
        {
            var (count, c) = EndCountOfLine(erWorld, p);
            var reading = count.Verdict();
            var lines = new List<string>
            {
                text,
                $"  {(count.Jumps.Count == 1 ? "jump" : "jumps")} {string.Join(", ", count.Jumps)} (c = {c}): {Strings(count.DarkStrings().Count, "dark")}, {Strings(count.LitStrings().Count, "lit")}",
                $"  {EndCountLine(count, reading)}",
            };
            switch (reading)
            {
                case EndCount.Reading.PalindromeByColour:
                    var colours = count.Colourings().Select(s => s.ToString(count.N)).ToList();
                    lines.Add($"  colourings: {string.Join(", ", colours.Take(8))}{(colours.Count > 8 ? $", and {colours.Count - 8} more" : "")}");
                    break;
                case EndCount.Reading.BrokenByWord:
                    var odd = count.Word()!;
                    string word = odd.Word.Replace("H^1·", "H·");
                    for (int i = count.Jumps.Count - 1; i >= 0; i--) word = word.Replace($"A{i}", count.Jumps[i]);
                    string trace = odd.TraceIm.IsZero ? $"{odd.TraceRe}"
                        : $"{odd.TraceRe}{(odd.TraceIm.Sign < 0 ? "-" : "+")}{System.Numerics.BigInteger.Abs(odd.TraceIm)}i";
                    lines.Add($"  odd word: Tr({word}) = {trace}");
                    break;
                case EndCount.Reading.PalindromeByElement:
                    var (element, check) = count.CertifyingFarElement()!.Value;
                    lines.Add($"  far element: W = {Sextant.SumOfStrings(element)}, W·W = {check.SquareScalar}·I");
                    break;
                case EndCount.Reading.PalindromeByGrammar:
                    var (kind, built) = count.GrammarElement()!.Value;
                    var square = count.CheckElement(built).SquareScalar;
                    lines.Add($"  grammar element ({kind}): W = {Sextant.SumOfStrings(built)}, "
                              + (square.IsZero ? "invertible by full rank modulo a prime" : $"W·W = {square}·I"));
                    break;
            }
            foreach (var line in lines) Console.WriteLine(line);
        }
        catch (Exception e) when (e is ArgumentException or FormatException or IndexOutOfRangeException
                                  || e is InvalidOperationException && e.Message.StartsWith("a span of", StringComparison.Ordinal))
        {
            Console.Error.WriteLine($"{text}: {e.Message} (endcount read N BONDS RATES [JUMP [STRINGS]], e.g. endcount read 3 XX:1,YY:1,ZZ:1 1,1,1 Z)");
            Environment.ExitCode = 2;
        }
    }
    return;
}

// ---- run mode "endcount": the palindrome as a count of the spectrum's two ends (F158) ----
// Adopted 2026-09-30 from docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md (claim PalindromeTwoEndCountClaim,
// witness `inspect --root twoend`, which ranks L on 4^N columns and stops at N = 4). Here each end is the
// commutator with H on a span of Pauli strings, dark (commuting with every jump) or lit (anticommuting),
// ranked over GF(p); a colouring certifies the palindrome, an odd word certifies its absence, the kernels
// lifted from GF(p) and checked exactly decide most of the rest, the grammar's element some of what they leave, and
// the ranks only what is left, as evidence, or not at all where they read the far bound above the near one.
if (args.Length > 0 && args[0] == "endcount")
{
    int en = args.Length > 1 ? int.Parse(args[1], System.Globalization.CultureInfo.InvariantCulture) : 10;
    if (en < 3 || en > EndCount.MaxSpanBits)
    {   // three sites for the router's window; past MaxSpanBits the canonical chain's span of 2^N strings is refused
        Console.WriteLine($"endcount takes N from 3 to {EndCount.MaxSpanBits} (the canonical chain's span has 2^N strings)");
        return;
    }
    var eworld = new World();
    string Put(int n, params (int Site, char Letter)[] ls)
    {
        var c = Enumerable.Repeat('I', n).ToArray();
        foreach (var (s, l) in ls) c[s] = l;
        return new string(c);
    }
    List<(string, long)> Heis(int n)
        => Enumerable.Range(0, n - 1).SelectMany(i => "XYZ".Select(p => (Put(n, (i, p), (i + 1, p)), 100L))).ToList();
    List<string> ZJumps(int n) => Enumerable.Range(0, n).Select(l => Put(n, (l, 'Z'))).ToList();
    string Show(EndCount e, EndCount.Reading r) => EndCountLine(e, r);

    Console.WriteLine($"the end count (F158): the spectrum pairs about -sigma exactly when dim ker L = dim ker(L + 2 sigma)");
    Console.WriteLine("  source docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md; string face experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md");
    Console.WriteLine();
    var canon = new EndCount(eworld, en, Heis(en), ZJumps(en));
    Console.WriteLine($"  the canonical chain, N = {en}, Heisenberg, Z on every site: spans of {canon.DarkStrings().Count} dark and {canon.LitStrings().Count} lit strings where L has 4^N = {System.Numerics.BigInteger.Pow(4, en)} columns");
    Console.WriteLine($"    {Show(canon, canon.Verdict(maxPower: 2, maxJumps: 1))}; F158 (f2) says N + 1 = {en + 1} at both ends");
    Console.WriteLine($"    colourings: {string.Join(", ", canon.Colourings().Select(s => s.ToString(en)))} (X^N is the one-sided factor R of Pi = R D)");
    var zfield = new EndCount(eworld, en, Heis(en).Append((Put(en, (0, 'Z')), 30L)).ToList(), ZJumps(en));
    var zw = zfield.Word(maxPower: 2, maxJumps: 1)!;
    Console.WriteLine($"  the same chain with a Z field 30 on site 0: the word {zw.Word} has trace {zw.TraceRe} = 2^N * 30, so no palindrome at any positive rate");
    Console.WriteLine($"    {Show(zfield, zfield.Verdict(maxPower: 2, maxJumps: 1))}");
    Console.WriteLine();
    var stageE = new EndCount(eworld, 3, new List<(string, long)> { ("XXI", 3), ("YYI", 3), ("IXX", 4), ("IYY", 4) }, new[] { "XII", "IZI", "IIY" });
    var ue = stageE.CheckElement(new List<(string, long)> { ("YYZ", 3), ("ZXX", 4) });
    Console.WriteLine("  beyond the colouring (the page's stage E: bonds 3(XX+YY), 4(XX+YY), jumps X, Z, Y): no colouring,");
    Console.WriteLine($"    but 3 YYZ + 4 ZXX is lit: {ue.AllLit}, commutes with H: {ue.CommutesWithH}, squares to {ue.SquareScalar} I, so it certifies the palindrome");
    Console.WriteLine($"    {Show(stageE, stageE.Verdict(maxPower: 2))}");
    int gn = Math.Min(en, 8);
    var golden = new List<(string, long)>();
    for (int w = 0; w + 2 < gn; w++)
        foreach (var (t, c) in new[] { ("XZX", 1L), ("XZY", 1L), ("YZX", 1L) })
            golden.Add((Put(gn, (w, t[0]), (w + 1, t[1]), (w + 2, t[2])), c));
    var gold = new EndCount(eworld, gn, golden, ZJumps(gn));
    Console.WriteLine($"  the golden router's chain, N = {gn} (windows XZX + XZY + YZX, Z on every site): colourings {gold.Colourings().Count},");
    Console.WriteLine($"    its far element is the router's identity column G = (x) g_l on the circle of lit colours (docked exactly in Z[phi] in the tests)");
    Console.WriteLine($"    {Show(gold, gold.Verdict(maxPower: 2, maxJumps: 1))}");
    var depol = new EndCount(eworld, 2, new List<(string, long)> { ("XX", 1), ("YY", 1), ("ZZ", 1) }, new[] { "XI", "YI", "ZI" });
    Console.WriteLine($"  a depolarized site (X, Y, Z on one site): {depol.LitStrings().Count} lit strings; {Show(depol, depol.Verdict(maxJumps: 1))}");
    Console.WriteLine();
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. Its parent is the frame: F158's class is every Hermitian involution and its proof");
    Console.WriteLine("  needs neither the mirror group nor the fold. MirrorGroup's R and Router's G are elements it DOCKS, not inherits.");
    Console.WriteLine($"    own       (left) : {string.Join(", ", canon.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", canon.Inherited)}");
    return;
}

// F138 off the letters: sextant tilted N TRIALS SEED draws settings on F138's bond classes under integer dephasing axes
// off the letters (TiltedAxes.Draw, the graphs of TiltedAxes.Graphs in turn) and reads the cube's rule and F138's
// clauses with directions against the sextant's decision
if (args.Length > 1 && args[0] == "sextant" && args[1] == "tilted")
{
    int tn = 3, trials = 200, seed = 1;
    if ((args.Length > 2 && !int.TryParse(args[2], out tn)) || (args.Length > 3 && !int.TryParse(args[3], out trials))
        || (args.Length > 4 && !int.TryParse(args[4], out seed)) || tn < 3 || tn > 6 || trials < 1)
    {
        Console.Error.WriteLine("sextant tilted N TRIALS SEED: N from 3 to 6 (a ring needs three sites), TRIALS at least 1");
        Environment.ExitCode = 2;
        return;
    }
    var rnd = new Random(seed);
    var graphs = TiltedAxes.Graphs(tn);
    var tally = new SortedDictionary<string, int>();
    void Count(string key) => tally[key] = tally.GetValueOrDefault(key) + 1;
    Console.WriteLine($"=== F138 off the letters: {trials} draws at N = {tn} on {string.Join(", ", graphs.Select(g => g.Name))}, seed {seed} ===");
    for (int t = 0; t < trials; t++)
    {
        var (gname, edges) = graphs[t % graphs.Count];
        var row = TiltedAxes.Draw(rnd, tn, edges);
        var kind = Sextant.Decide(row.Setting(), colourLaw: false).Kind;      // F169 is the rule's own law under Heisenberg bonds
        bool rule = row.Rule(), clauses = row.Clauses();
        bool exact = kind is Sextant.Palindrome.Witnessed or Sextant.Palindrome.Obstructed;
        Count($"{gname,-6} {(exact ? kind.ToString() : "undecided (" + kind + ")")}");
        Count($"{gname,-6} rule {(rule ? "yes" : "no")} against the decision: {(!exact ? "undecided" : rule == (kind == Sextant.Palindrome.Witnessed) ? "agrees" : "DISAGREES")}");
        if (exact && clauses != (kind == Sextant.Palindrome.Witnessed))
            Count($"{gname,-6} F138's clauses with directions: {(clauses ? "yes, decision no" : "no, decision yes")}");
        if (!exact || rule != (kind == Sextant.Palindrome.Witnessed))
            Console.WriteLine($"  {kind}, rule {rule}: {row}");
    }
    foreach (var (key, v) in tally) Console.WriteLine($"  {key}: {v}");
    return;
}

// A setting of one's own, one line, shared by sextant decide, theodolite read, endcount read and carrier: N BONDS RATES
// [JUMP [STRINGS]], or @FILE with one such line per setting ('#' starts a comment line). BONDS "XX:1,XY:2,ZZ:1" places
// each template on every window of the open chain (a one-letter template is a field on every site, a template of length
// N is that one string, so "XXI:1,IXX:1,XIX:1" is a triangle and "ZII:1" a field on site 0 alone); JUMP one kind (loss,
// gain, X, Y or Z) or several joined by '+', each on every site; RATES one entry per site, an integer for each kind
// joined by '/' in the order of JUMP, 0 where a site has no jump of that kind, so "3/1,2/1 loss+gain" cools and heats
// two sites at two ratios and "1,0,1 Z" dephases the ends. STRINGS "ZZ:3,ZX:1" gives jump strings, rho -> J·rho·J at a
// rate, each template placed on every window as in BONDS (a template of length N is that one string, one letter is that
// jump on every site), so on two sites "1/1,0/0 X+Y ZZ:9,ZX:3,ZY:3" is the sodium nucleus's five jumps with XI and YI
// among the one-site ones.
List<string[]> SettingLines(string[] a, int from) => a.Length > from && a[from].StartsWith('@')
    ? FileLines(a[from][1..]) ?? new List<string[]>()
    : new List<string[]> { a.Skip(from).ToArray() };
// The lines of an @FILE, blank lines and '#' comment lines skipped, each split at its spaces; a file that cannot be
// read is refused on the error stream with the exit code 2, and null comes back.
List<string[]>? FileLines(string path)
{
    try
    {
        return File.ReadAllLines(path).Where(l => !string.IsNullOrWhiteSpace(l) && !l.TrimStart().StartsWith('#'))
            .Select(l => l.Split(' ', StringSplitOptions.RemoveEmptyEntries)).ToList();
    }
    catch (Exception e) when (e is IOException or UnauthorizedAccessException or ArgumentException or NotSupportedException)
    {
        Console.Error.WriteLine($"@{path}: {e.Message}");
        Environment.ExitCode = 2;
        return null;
    }
}
// The end count of a setting line, shared by endcount read and carrier so that a line reads alike at both: every
// one-site jump kind a Pauli letter (X, Y or Z), whatever its rates, and every rate nonnegative; a jump at rate zero is
// no jump, and every other goes to EndCount as a Pauli string, the one-site jumps site by site and then the jump
// strings, its rate left behind (F158's two ends do not see the size of a positive rate). Also c = 2·sigma, twice the
// summed rates.
(EndCount Count, System.Numerics.BigInteger C) EndCountOfLine(World world, string[] p)
{
    var (n, h, jumps, strings) = ParseSettingLine(p, "Z");
    if ((p.Length > 3 ? p[3] : "Z").Split('+').FirstOrDefault(k => k is not ("X" or "Y" or "Z")) is { } bad)
        throw new ArgumentException($"jump {bad}: the end count reads Pauli jumps, X, Y or Z");
    if (jumps.Any(j => j.Rate < 0) || strings.Any(j => j.Rate < 0)) throw new ArgumentException("rates are nonnegative");
    var letters = jumps.Select(j => new string('I', j.Site) + j.Kind + new string('I', n - 1 - j.Site))
        .Concat(strings.Where(j => j.Rate != 0).Select(j => j.Jump.ToString(n))).ToList();
    var c = 2 * (jumps.Aggregate(System.Numerics.BigInteger.Zero, (s, j) => s + j.Rate)
                 + strings.Aggregate(System.Numerics.BigInteger.Zero, (s, j) => s + j.Rate));
    return (new EndCount(world, n, h.Select(t => (t.Term.ToString(n), t.Coefficient)).ToList(), letters), c);
}
// The end count's two ends as the endcount demo and endcount read print them: the upper bounds, the exact lower bounds
// from single strings and with the lifted kernels, and the reading with whether it is exact, a rank reading, or one where
// the ranks decide nothing.
string EndCountLine(EndCount e, EndCount.Reading r)
{
    var up = e.UpperCounts();
    var lo = e.LowerCounts();
    var li = e.LiftedLowerCounts();
    return $"near {up.Near}, far {up.Far} (upper bounds; exact lower bounds {lo.Near}, {lo.Far} from single strings, {li.Near}, {li.Far} with the lifted kernels); {r}"
         + (EndCount.IsExact(r) ? " (exact)" : r == EndCount.Reading.Undecided ? " (the ranks decide nothing)" : " (a rank reading)");
}
string Strings(int k, string kind) => $"{k} {kind} string{(k == 1 ? "" : "s")}";
(int N, List<(PauliString Term, long Coefficient)> H, List<(int Site, string Kind, long Rate)> Jumps, List<(PauliString Jump, long Rate)> Strings) ParseSettingLine(string[] p, string defaultJump)
{
    // a number past the 64-bit integers is refused like any other malformed entry, not thrown past the door's catch
    static long Integer(string s) { try { return long.Parse(s); } catch (OverflowException) { throw new ArgumentException($"{s} lies past the 64-bit integers"); } }
    if (p.Length < 3 || p.Length > 5) throw new ArgumentException("N BONDS RATES [JUMP [STRINGS]]");
    long sites0 = Integer(p[0]);
    if (sites0 < 1 || sites0 > PauliString.MaxSites) throw new ArgumentException($"N = {sites0}: a line takes 1 to {PauliString.MaxSites} sites");
    int n = (int)sites0;
    var h = new List<(PauliString, long)>();
    foreach (var q in p[1].Split(',').Select(t => t.Split(':')))
    {
        if (q.Length != 2) throw new ArgumentException($"bond {string.Join(":", q)}: TEMPLATE:COEFFICIENT");
        if (q[0].Length == 0 || q[0].Length > n) throw new ArgumentException($"template {q[0]}: 1 to {n} letters");
        long c = Integer(q[1]);
        foreach (var placed in LetterCube.ChainTerms(new[] { q[0] }, n)) h.Add((placed, c));
    }
    var kinds = (p.Length > 3 ? p[3] : defaultJump).Split('+');
    foreach (var k in kinds) JumpMatrix(k);
    if (kinds.Distinct().Count() != kinds.Length) throw new ArgumentException($"jump {string.Join("+", kinds)}: each kind once");
    var sites = p[2].Split(',');
    if (sites.Length != n) throw new ArgumentException($"{sites.Length} rates for {n} sites");
    var jumps = new List<(int, string, long)>();
    for (int l = 0; l < n; l++)
    {
        var r = sites[l].Split('/');
        if (r.Length != kinds.Length) throw new ArgumentException($"site {l}: {r.Length} rates for {kinds.Length} jump kinds ({string.Join("+", kinds)})");
        for (int j = 0; j < kinds.Length; j++)
            if (Integer(r[j]) is var v && v != 0) jumps.Add((l, kinds[j], v));
    }
    var strings = new List<(PauliString, long)>();
    if (p.Length > 4)
        foreach (var q in p[4].Split(',').Select(t => t.Split(':')))
        {
            if (q.Length != 2) throw new ArgumentException($"jump string {string.Join(":", q)}: TEMPLATE:RATE");
            if (q[0].Length == 0 || q[0].Length > n) throw new ArgumentException($"jump string {q[0]}: 1 to {n} letters");
            if (q[0].All(c => c == 'I')) throw new ArgumentException($"jump string {q[0]}: the identity is no jump");
            long rate = Integer(q[1]);
            foreach (var placed in LetterCube.ChainTerms(new[] { q[0] }, n)) strings.Add((placed, rate));
        }
    return (n, h, jumps, strings);
}
// The inputs of a setting line, for the sextant's reading at every value: one for each Pauli string BONDS places on the
// chain, its coefficients summed over the templates that place it; one for each entry of RATES, a site and a kind, zero
// included, named by its kind and site (X light on site 0, loss on site 2); one for each string STRINGS places, its rates
// summed. A term of H is named by its placed string. Each comes with its part, the setting of that input
// alone at one. The line is read by ParseSettingLine first, so a malformed one is refused there; the rates are read
// again here from the line itself, since the parse drops a zero rate.
List<Sextant.Input> SettingInputs(string[] p, string defaultJump)
{
    var (n, h, _, strings) = ParseSettingLine(p, defaultJump);
    var noJumps = Array.Empty<(int, LetterCube.Gauss[,], long)>();
    var noTerms = Array.Empty<(PauliString, long)>();
    var inputs = new List<Sextant.Input>();
    foreach (var g in h.GroupBy(t => t.Term))
        inputs.Add(new(g.Key.ToString(n), g.Sum(t => t.Coefficient), new Sextant.Setting(n, new[] { (g.Key, 1L) }, noJumps)));
    var kinds = (p.Length > 3 ? p[3] : defaultJump).Split('+');
    var sites = p[2].Split(',');
    for (int l = 0; l < n; l++)
    {
        var r = sites[l].Split('/');
        for (int j = 0; j < kinds.Length; j++)
            inputs.Add(new(kinds[j] is "loss" or "gain" ? $"{kinds[j]} on site {l}" : $"{kinds[j]} light on site {l}",
                long.Parse(r[j], System.Globalization.CultureInfo.InvariantCulture),
                new Sextant.Setting(n, noTerms, new[] { (l, JumpMatrix(kinds[j]), 1L) })));
    }
    foreach (var g in strings.GroupBy(t => t.Jump))
        inputs.Add(new($"{g.Key.ToString(n)} as a jump", g.Sum(t => t.Rate),
            new Sextant.Setting(n, noTerms, noJumps, new[] { (g.Key, 1L) })));
    return inputs;
}
LetterCube.Gauss[,] JumpMatrix(string jump) => jump switch
{
    "loss" => LetterCube.Lowering,
    "gain" => LetterCube.Raising,
    "X" or "Y" or "Z" => LetterCube.LetterMatrix(jump[0]),
    var other => throw new ArgumentException($"jump {other}: loss, gain, X, Y or Z"),
};

// the sextant asked of a setting of one's own: sextant decide N BONDS RATES [JUMP [STRINGS]] (JUMP loss by default) or @FILE
if (args.Length > 1 && args[0] == "sextant" && args[1] == "decide")
{
    foreach (var p in SettingLines(args, 2))
    {
        string text = string.Join(" ", p);
        try
        {
            var (dn, dh, djumps, dstrings) = ParseSettingLine(p, "loss");
            var setting = new Sextant.Setting(dn, dh, djumps.Select(j => (j.Site, JumpMatrix(j.Kind), j.Rate)), dstrings);
            var dd = Sextant.Decide(setting);
            Console.WriteLine($"{text}  ->  {dd.Kind}: {dd.Detail}");
            if (dd.Kind == Sextant.Palindrome.Witnessed) Console.WriteLine($"    {Sextant.EveryValue(setting, SettingInputs(p, "loss")).Line}");
            if (Sextant.Sectors(setting) is { } sectors) Console.WriteLine($"    within sectors: {sectors.Detail}");
        }
        catch (Exception e) when (e is ArgumentException or FormatException or IndexOutOfRangeException)
        {
            Console.Error.WriteLine($"{text}: {e.Message} (sextant decide N BONDS RATES [JUMP [STRINGS]], e.g. sextant decide 3 XX:1,XY:2,ZZ:1 1,2,1 loss or sextant decide 2 XX:1,YY:1 3/1,2/1 loss+gain)");
            Environment.ExitCode = 2;
        }
    }
    return;
}

// the theodolite asked of a setting of one's own: theodolite read N BONDS RATES [JUMP [STRINGS]] (JUMP Z by default) or
// @FILE; every way it reads (site-local, after a relabelling of the sites, in a turned frame, conditioned on the bits
// of the controls, unwatched sites where H uses exactly one letter other than I) for each relation (the Pi-reflection
// -L - c, the reflection -L^dagger - c, the copy), the first reading of each printed and the silences named; a silence
// decides nothing (sextant decide asks the rest, on up to six sites)
if (args.Length > 1 && args[0] == "theodolite" && args[1] == "read")
{
    var ways = new (string Name, Func<Theodolite.Setting, Theodolite.Relation, Theodolite.Reading?> Read)[]
    {
        ("site-local", (st, r) => Theodolite.Read(st, r)),
        ("relabelled", (st, r) => Theodolite.ReadRelabelled(st, r)),
        ("turned frame", (st, r) => Theodolite.ReadRotated(st, r)),
        ("sectors", (st, r) => Theodolite.ReadSectors(st, r)),
    };
    var relations = new[] { (Theodolite.Relation.Pi, "the Pi-reflection -L - c"),
                            (Theodolite.Relation.Reflection, "the reflection -L^dagger - c"),
                            (Theodolite.Relation.Copy, "the copy L") };
    foreach (var p in SettingLines(args, 2))
    {
        string text = string.Join(" ", p);
        try
        {
            var (tn, th, tjumps, tstrings) = ParseSettingLine(p, "Z");
            var ts = new Theodolite.Setting(tn, th, tjumps.Select(j => (j.Site, JumpMatrix(j.Kind), j.Rate)), tstrings);
            Console.WriteLine(text);
            foreach (var (rel, form) in relations)
            {
                var silent = new List<string>();
                foreach (var (wayName, read) in ways)
                {
                    if (read(ts, rel) is not { } r) { silent.Add(wayName); continue; }
                    Console.WriteLine($"  {form}, {wayName}:");
                    foreach (var line in r.Lines()) Console.WriteLine($"    {line}");
                }
                if (silent.Count == ways.Length) Console.WriteLine($"  {form}: silent in every way");
                else if (silent.Count > 0) Console.WriteLine($"  {form}: silent {string.Join(", ", silent)}");
            }
        }
        catch (Exception e) when (e is ArgumentException or FormatException or IndexOutOfRangeException)
        {
            Console.Error.WriteLine($"{text}: {e.Message} (theodolite read N BONDS RATES [JUMP [STRINGS]], e.g. theodolite read 3 XX:1,YY:1,ZZ:1 1,1,1 Z)");
            Environment.ExitCode = 2;
        }
    }
    return;
}

// the carrier of a setting of one's own: carrier N BONDS RATES [JUMP [STRINGS]] (JUMP X, Y or Z, or several joined by
// '+', Z by default; each Pauli jump on every site where its rate is nonzero, and each jump string at a nonzero rate,
// the rate's size not entering F158's count) or @FILE; a span past the end count's cap is refused like a malformed
// line, a line past the carrier's ten sites too, and a coefficient past the end count's integer ceiling, 2^62 after the
// terms on one string are summed, all before anything of the line is printed
if (args.Length > 1 && args[0] == "carrier")
{
    var ccWorld = new World();
    foreach (var p in SettingLines(args, 1))
    {
        string text = string.Join(" ", p);
        try
        {
            var (count, _) = EndCountOfLine(ccWorld, p);
            var (near, far) = count.UpperCounts();
            var car = Carrier.Of(count);
            Console.WriteLine(text);
            Console.WriteLine($"  the end count's upper bounds: near {near}, far {far}");
            if (car is null)
            {
                Console.WriteLine((near, far) == (1, 1)
                    ? "  no carrier read: the far element neither certifies as an exact element nor is the row's one colouring"
                    : "  no carrier: a carrier needs near = far = 1 (a row that does not pair has none, a larger far end leaves the identity's image open)");
                continue;
            }
            var homogeneous = "XYZ".Where(q => car.Turns[q] is not null).Select(q => $"{q}{(car.Turns[q] == 1 ? '+' : '-')}").ToList();
            Console.WriteLine($"  carrier: {car.Element.Count} strings, heights [{string.Join(" ", car.Heights)}], " +
                              $"turns {(homogeneous.Count == 0 ? "none" : string.Join(" ", homogeneous))}, sheets {car.Sheets}");
            var points = car.Points;
            for (int i = 0; i < car.Element.Count; i++)
                Console.WriteLine($"    {car.Element[i].Coefficient,6} {car.Element[i].Letters}   (k_Z, k_X, k_Y) = ({points[i].KZ}, {points[i].KX}, {points[i].KY})");
        }
        catch (Exception e) when (e is ArgumentException or FormatException or IndexOutOfRangeException
                                  || e is InvalidOperationException && e.Message.StartsWith("a span of", StringComparison.Ordinal))
        {
            Console.Error.WriteLine($"{text}: {e.Message} (carrier N BONDS RATES [JUMP [STRINGS]], e.g. carrier 3 XXI:3,YYI:3,ZZI:3,XIX:6,YIY:6,ZIZ:6,IXX:-2,IYY:-2,IZZ:-2,IXI:1,IIY:1 1,0,0 Z)");
            Environment.ExitCode = 2;
        }
    }
    return;
}

if (args.Length > 0 && args[0] == "sextant")
{
    int sn3 = 3;
    if (args.Length > 1 && !int.TryParse(args[1], out sn3)) sn3 = -1;
    if (sn3 < 1 || sn3 > 4)
    {
        Console.Error.WriteLine("sextant N: N from 1 to 4");
        Environment.ExitCode = 2;
        return;
    }
    var sextant = new Sextant(new LetterCube(new World()));
    int mn = sn3;
    Console.WriteLine($"=== the sextant: the cube's moves asked of a setting, the Heisenberg chain at N = {mn} (docs/THE_ONE_SQUARE.md §9) ===");
    Console.WriteLine("  on L_H keeps / flips / breaks,");
    Console.WriteLine("  on the dissipator keeps / reflects (with c) / breaks, and the verdict on the full L; then the search over the whole one-site closure.");
    var settings = new (string, Sextant.Setting)[]
    {
        ("Z dephasing at 1", Sextant.Setting.Chain(mn, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) }, Sextant.Setting.OnEverySite(mn, LetterCube.LetterMatrix('Z'), 1))),
        ("loss sigma^- at 2", Sextant.Setting.Chain(mn, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) }, Sextant.Setting.OnEverySite(mn, LetterCube.Lowering, 2))),
        ("thermal: loss 3, gain 1", Sextant.Setting.Chain(mn, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) },
            Sextant.Setting.OnEverySite(mn, LetterCube.Lowering, 3).Concat(Sextant.Setting.OnEverySite(mn, LetterCube.Raising, 1)))),
    };
    foreach (var (sname, setting) in settings)
    {
        Console.WriteLine($"  {sname}:");
        foreach (var mv in LetterCube.TableMoves(mn))
        {
            var rd = Sextant.Ask(setting, mv);
            string cText = rd.C != "" ? $" (c = {rd.C})" : "";
            Console.WriteLine($"    {mv.Name,-34} L_H {rd.OnH,-6}  D {rd.OnD,-8}{cText,-10} -> {rd.Verdict}");
        }
        var found = Sextant.Search(setting);
        Console.WriteLine($"    search: {found.Count(f => f.Reading.Verdict == Sextant.Verdict.Copy)} copies, {found.Count(f => f.Reading.Verdict == Sextant.Verdict.Reflection)} reflections (-L^dagger - c) and {found.Count(f => f.Reading.Verdict == Sextant.Verdict.PiReflection)} Pi-reflections (-L - c) among the closure; the reflections:");
        foreach (var f in found.Where(f => f.Reading.Verdict == Sextant.Verdict.Reflection))
            Console.WriteLine($"      {f.Map.Describe()}  (c = {f.Reading.C})");
    }
    Console.WriteLine();
    Console.WriteLine();
    Console.WriteLine($"  THE DECISION (does the spectrum pair about -c/2?), chains at N = {mn}: a witness is a yes, an odd centred trace");
    Console.WriteLine("  that is not zero is a no for every element (both exact); odd traces vanishing modulo two primes with no witness are");
    Console.WriteLine("  evidence of a pairing the search does not see, not a proof.");
    foreach (var (dname, dsetting) in new (string, Sextant.Setting)[]
    {
        ("Heisenberg, thermal (loss 3, gain 1)", Sextant.Setting.Chain(mn, new[] { ("XX", 1L), ("YY", 1L), ("ZZ", 1L) },
            Sextant.Setting.OnEverySite(mn, LetterCube.Lowering, 3).Concat(Sextant.Setting.OnEverySite(mn, LetterCube.Raising, 1)))),
        ("DNA model: X fields, ZZ, loss, gain and Z", Sextant.Setting.Chain(mn, new[] { ("X", -1L), ("ZZ", 2L) },
            Sextant.Setting.OnEverySite(mn, LetterCube.Lowering, 3).Concat(Sextant.Setting.OnEverySite(mn, LetterCube.Raising, 1)).Concat(Sextant.Setting.OnEverySite(mn, LetterCube.LetterMatrix('Z'), 1)))),
        ("DM bonds XY - YX, loss", Sextant.Setting.Chain(mn, new[] { ("XY", 1L), ("YX", -1L) }, Sextant.Setting.OnEverySite(mn, LetterCube.Lowering, 1))),
    })
    {
        var dec = Sextant.Decide(dsetting);
        Console.WriteLine($"    {dname,-44} {dec.Kind}: {dec.Detail}");
    }
    if (mn >= 2)
    {
        Console.WriteLine();
        Console.WriteLine("  THE INTERTWINING (Intertwines), the relation for a map with a kernel: a sandwich sum M, a sum of sandwiches (SandwichSum), the ladders maps with a kernel, set beside two settings,");
        Console.WriteLine("  M L_from = Lambda M exactly in the string basis, c read off the identity and not the trace; the two ladders of the doubled");
        Console.WriteLine($"  picture (F125's eta ladder Phi, F142's spin ladder S+, Jordan-Wigner strings on the letters) on the XY chain at N = {mn} under Z light at 1,");
        Console.WriteLine("  and, from N = 3, on the XY ring by height parity (the even heights are the blocks whose two sides share a flux; each ladder");
        Console.WriteLine("  serves on its own parity of the height, Phi on the even one, S+ on the ring's own, and both land on the ring with its wrap bond reversed).");
        var xyChain = Sextant.Setting.Chain(mn, new[] { ("XX", 1L), ("YY", 1L) }, Sextant.Setting.OnEverySite(mn, LetterCube.LetterMatrix('Z'), 1));
        var shiftR = LetterCube.TableMoves(mn).Single(m => m.Name.StartsWith("R,"));
        foreach (var (lname, ladder) in new[] { ("Phi", SandwichSum.EtaLadder(mn)), ("S+", SandwichSum.SpinLadder(mn)), ("Phi without its strings", SandwichSum.EtaLadder(mn, strings: false)),
                                              ("S+ without its stagger", SandwichSum.SpinLadder(mn, staggered: false)), ("Phi then R", SandwichSum.EtaLadder(mn).Then(shiftR, "Phi then R")) })
        {
            var it = Sextant.Intertwines(xyChain, xyChain, ladder);
            Console.WriteLine($"    chain, {lname,-24} L_H {it.OnH,-6}  D {it.OnD,-8}{(it.C != "" ? $" (c = {it.C})" : ""),-10} -> {it.Verdict}, rank {it.Rank}");
        }
        if (mn >= 3)
        {
            Sextant.Setting XyRing(long wrap)
            {
                var terms = LetterCube.ChainTerms(new[] { "XX", "YY" }, mn).Select(t => (t, 1L)).ToList();
                var letters = Enumerable.Repeat('I', mn).ToArray();
                letters[0] = 'X'; letters[mn - 1] = 'X';
                terms.Add((PauliString.Parse(new string(letters)), wrap));
                letters[0] = 'Y'; letters[mn - 1] = 'Y';
                terms.Add((PauliString.Parse(new string(letters)), wrap));
                return new Sextant.Setting(mn, terms, Sextant.Setting.OnEverySite(mn, LetterCube.LetterMatrix('Z'), 1));
            }
            var xyRing = XyRing(1);
            var reversedRing = XyRing(-1);
            foreach (var (lname, ladder, target, tname, parity) in new (string, SandwichSum, Sextant.Setting, string, int?)[]
            {
                ("Phi", SandwichSum.EtaLadder(mn), reversedRing, "the ring with its wrap bond reversed", 0),
                ("Phi", SandwichSum.EtaLadder(mn), xyRing, "the ring itself", 0),
                ("Phi squared", SandwichSum.EtaLadder(mn).Then(SandwichSum.EtaLadder(mn), "Phi squared"), xyRing, "the ring itself", 0),
                ("Phi", SandwichSum.EtaLadder(mn), reversedRing, "the ring with its wrap bond reversed", 1),
                ("S+", SandwichSum.SpinLadder(mn), reversedRing, "the ring with its wrap bond reversed", 0),
                ("S+", SandwichSum.SpinLadder(mn), xyRing, "the ring itself", 0),
                ("S+", SandwichSum.SpinLadder(mn), reversedRing, "the ring with its wrap bond reversed", 1),
            })
            {
                var it = Sextant.Intertwines(xyRing, target, ladder, parity);
                Console.WriteLine($"    ring -> {tname,-38} {lname,-12} {(parity == 0 ? "even" : "odd"),-5} heights: L_H {it.OnH,-6}  D {it.OnD,-6} -> {it.Verdict}");
            }
        }
    }
    Console.WriteLine();
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. The sextant reads with the cube: coordinates, heights, steps, arrows and moves are");
    Console.WriteLine("  inherited; the verdict, the search, the decision, the sectors and the intertwining are its own.");
    Console.WriteLine($"    own       (left) : {string.Join(", ", sextant.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", sextant.Inherited)}");
    return;
}

// ---- run mode "carrier": the census's carriers (simulations/far_element_sheets_census.py, part 1), read as objects ----
if (args.Length > 0 && args[0] == "carrier")
{
    var cworld = new World();
    string One(int n, int s, char c) { var a = new string('I', n).ToCharArray(); a[s] = c; return new string(a); }
    string Two(int n, int i, int j, char c) { var a = new string('I', n).ToCharArray(); a[i] = c; a[j] = c; return new string(a); }
    EndCount Row(int n, (int, int, long)[] bonds, (int, long, long)[] fields)
    {
        var h = new List<(string, long)>();
        foreach (var (i, j, w) in bonds)
            if (w != 0) foreach (char c in "XYZ") h.Add((Two(n, i, j, c), w));
        foreach (var (s, x, y) in fields)
        {
            if (x != 0) h.Add((One(n, s, 'X'), x));
            if (y != 0) h.Add((One(n, s, 'Y'), y));
        }
        return new EndCount(cworld, n, h, new[] { One(n, 0, 'Z') });
    }
    (int, int, long)[] Tri(long du, long dv, long uv) => new[] { (0, 1, du), (0, 2, dv), (1, 2, uv) };
    var rows = new (string Name, EndCount Count)[]
    {
        ("A, colouring", Row(3, Tri(1, 2, 3), new[] { (0, 1L, 0L), (1, 2L, 0L), (2, 3L, 0L) })),
        ("B, SWAP times letters", Row(3, Tri(2, 2, 3), new[] { (0, 1L, 1L), (1, 3L, 4L), (2, 4L, 3L) })),
        ("C, e2 = 0", Row(3, Tri(3, 6, -2), new[] { (1, 3L, 4L), (2, 5L, 0L) })),
        ("D, d at an end, sum zero", Row(3, Tri(1, 0, 3), new[] { (0, 1L, 0L), (1, -1L, -2L), (2, 0L, 2L) })),
        ("E", Row(3, Tri(1, 2, 6), new[] { (1, 8L, 0L), (2, -5L, 3L) })),
        ("E's corner", Row(3, Tri(2, -2, 0), new[] { (1, 1L, 4L), (2, 4L, 1L) })),
        ("N = 4 family", Row(4, new[] { (1, 2, 2L), (0, 1, 1L), (0, 2, -1L), (1, 3, -1L), (2, 3, 1L) },
            new[] { (1, -1L, 0L), (2, 1L, 0L), (3, 0L, 3L) })),
    };
    Console.WriteLine("Carrier: the far element W of a row that pairs through one, read on the letter cube and beside it");
    Console.WriteLine("  (heights k_Z; the turns by P^N under which W is homogeneous, + where the turn keeps W and - where it");
    Console.WriteLine("  reverses it; its sheets beyond the subgroup of the jumps and the strings keeping or reversing all of H)");
    Console.WriteLine();
    foreach (var (name, count) in rows)
    {
        var car = Carrier.Of(count);
        if (car is null) { Console.WriteLine($"  {name,-26} no carrier"); continue; }
        var homogeneous = "XYZ".Where(p => car.Turns[p] is not null).Select(p => $"{p}{(car.Turns[p] == 1 ? '+' : '-')}").ToList();
        Console.WriteLine($"  {name,-26} {car.Element.Count,3} strings, heights [{string.Join(" ", car.Heights)}], " +
                          $"turns {(homogeneous.Count == 0 ? "none" : string.Join(" ", homogeneous))}, sheets {car.Sheets}");
    }
    var shown = Carrier.Of(rows[2].Count)!;
    Console.WriteLine();
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. The carrier hangs on the end count, whose readings arrive as inheritance with the");
    Console.WriteLine("  frame's; the points, the turns and the sheets are its own.");
    Console.WriteLine($"    own       (left) : {string.Join(", ", shown.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", shown.Inherited)}");
    return;
}

if (args.Length > 0 && args[0] == "lettercube")
{
    int ln = 4;
    if (args.Length > 1 && !int.TryParse(args[1], out ln)) ln = -1;
    if (ln < 1 || ln > 8)
    {
        Console.Error.WriteLine("lettercube N: N from 1 to 8");
        Environment.ExitCode = 2;
        return;
    }
    var lcube = new LetterCube(new World());
    Console.WriteLine($"=== the letter cube, N = {ln} (docs/THE_ONE_SQUARE.md §7) ===");
    Console.WriteLine("  the letters: I (0,0,0), X (1,0,1), Y (1,1,0), Z (0,1,1) in (k_Z, k_X, k_Y), k_P = letters anticommuting with P");
    var lpoints = LetterCube.Points(ln);
    Console.WriteLine($"  {1L << (2 * ln)} strings on {lpoints.Count} lattice points, the even points of the tetrahedron, C(N+3, 3) = {LetterCube.TetrahedronCount(ln)}");
    Console.WriteLine($"  the centre (N/2, N/2, N/2): {LetterCube.CentreCount(ln)} strings (only when 4 | N)");
    Console.WriteLine("  the edges R exchanges, (k_Z, k_X, k_Y) -> (N - k_Z, k_X, N - k_Y):");
    long rAgrees = 0, rTotal = 0, quietToFar = 0;
    foreach (var ls in LetterCube.Strings(ln))
    {
        var lp = LetterCube.Coordinates(ls);
        var limage = LetterCube.Coordinates(LetterCube.RightByXN(ls, ln));
        rTotal++;
        if (limage == LetterCube.RAsPoint(lp, ln)) rAgrees++;
        if (lp.KZ == 0 && limage.KZ == ln) quietToFar++;
    }
    Console.WriteLine($"    R applied letter by letter lands on (N - k_Z, k_X, N - k_Y) for {rAgrees} of {rTotal} strings;");
    Console.WriteLine($"    it carries all {quietToFar} populations {{I, Z}}^N (k_Z = 0) onto the far edge k_Z = N");
    Console.WriteLine("  the height of a string under dephasing at one rate per letter, 2(g_Z k_Z + g_X k_X + g_Y k_Y); which half-turns pair the rates:");
    foreach (var (gz, gx, gy) in new[] { (1L, 0L, 0L), (0L, 1L, 1L), (1L, 1L, 1L), (2L, 0L, 1L) })
        Console.WriteLine($"    (g_Z, g_X, g_Y) = ({gz}, {gx}, {gy}): half-turns about [{string.Join(", ", LetterCube.PairingHalfTurns(gz, gx, gy))}]");
    Console.WriteLine("  the Hamiltonian's steps (§8) on the chain, every step (dk_Z, dk_X, dk_Y) the placed terms make:");
    int sn = Math.Min(ln, 4);
    foreach (var (name, templates) in new[] { ("Heisenberg XX + YY + ZZ", new[] { "XX", "YY", "ZZ" }), ("XY XX + YY", new[] { "XX", "YY" }),
                                              ("Ising ZZ", new[] { "ZZ" }), ("Heisenberg + an X field", new[] { "XX", "YY", "ZZ", "X" }) })
    {
        // the templates have at most two letters, so only N = 1 leaves one out: no bond fits on one site
        var placed = LetterCube.ChainTerms(templates, sn);
        if (placed.Count == 0)
        {
            Console.WriteLine($"    {name} (N = {sn}): none, no term fits on one site");
            continue;
        }
        var mv = LetterCube.Moves(placed, sn).OrderBy(d => (d.KZ, d.KX, d.KY));
        string leftOut = templates.Any(t => t.Length > sn) ? ", from the field alone: no bond fits on one site" : "";
        Console.WriteLine($"    {name} (N = {sn}): {string.Join(" ", mv)}{leftOut}");
    }
    Console.WriteLine("    a bond steps w by one; P (x) P steps +-2 along one axis other than P; a field P steps on a face diagonal of k_P = const");
    Console.WriteLine("  the arrows of a jump (§9): heights (rates of I, X, Y, Z) and arrows (moves between letters), from its Pauli-transfer matrix:");
    foreach (var (name, jumps) in new (string, (LetterCube.Gauss[,], long)[])[]
    {
        ("dephasing Z at 1", new[] { (LetterCube.LetterMatrix('Z'), 1L) }),
        ("loss sigma^- at 4", new[] { (LetterCube.Lowering, 4L) }),
        ("gain sigma^+ at 4", new[] { (LetterCube.Raising, 4L) }),
        ("thermal: loss 3, gain 1", new[] { (LetterCube.Lowering, 3L), (LetterCube.Raising, 1L) }),
        ("infinite temperature: loss 2, gain 2", new[] { (LetterCube.Lowering, 2L), (LetterCube.Raising, 2L) }),
    })
    {
        var t4 = LetterCube.TransferTimesFour(jumps);
        var heights = LetterCube.HeightsTimesFour(t4).Select(h => h.Re / 4.0);
        var arrows = LetterCube.Arrows(t4).Select(x => $"{x.From} -> {x.To} ({x.CoefficientTimesFour.Re / 4.0})");
        Console.WriteLine($"    {name}: heights [{string.Join(", ", heights)}], arrows [{string.Join(", ", arrows)}]");
    }
    Console.WriteLine();
    Console.WriteLine($"  the moves (§9): the one-site closure of the generators, {LetterCube.Closure().Count} maps modulo a global phase; asked of a setting: run mode `sextant N`");
    Console.WriteLine();
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. The axes are 'anticommutes with the frame's z, x, y': the frame is inherited,");
    Console.WriteLine("  the coordinates, the heights, the steps, the arrows and the moves are the cube's own.");
    Console.WriteLine($"    own       (left) : {string.Join(", ", lcube.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", lcube.Inherited)}");
    return;
}

// the sieve on cells of one's own: sieve cells MAXN TEMPLATES [JUMPS] [NAME], or sieve cells MAXN @FILE with one such
// line per cell ('#' starts a comment line). TEMPLATES "XY:1,YX:1" places each template on every window of the chain
// and of the ring (a one-letter template is a field on every site, I a site the template skips, so "XIZ:1" reaches
// three sites); JUMPS the dephasing letters on every site (Z by default); the cell's letters, verdict and readers
// are printed on chain and ring. A cell drops identity letters at a template's ends, so on the chain "IXZX" is read as
// "XZX" on every window of three sites, not on every window of four (the classifier's convention); a line with such a
// template says so.
if (args.Length > 1 && args[0] == "sieve" && args[1] == "cells")
{
    if (args.Length < 4 || !int.TryParse(args[2], out int scMaxN) || scMaxN < 3 || scMaxN > 10)
    {
        Console.Error.WriteLine("sieve cells MAXN TEMPLATES [JUMPS] [NAME] or sieve cells MAXN @FILE, MAXN 3..10, e.g. sieve cells 6 XXX:1,XYX:1 Z");
        Environment.ExitCode = 2;
        return;
    }
    // a coefficient past the 64-bit integers is refused like any other malformed entry, as on the setting lines
    static long CellCoefficient(string s) { try { return long.Parse(s); } catch (OverflowException) { throw new ArgumentException($"{s} lies past the 64-bit integers"); } }
    var scLines = args[3].StartsWith('@') ? FileLines(args[3][1..]) : new List<string[]> { args.Skip(3).ToArray() };
    if (scLines is null) return;
    Console.WriteLine($"=== the sieve on cells of one's own, N up to {scMaxN} ===");
    Console.WriteLine("  letters per N from the smallest: E theodolite, S/s stitch (with / without a reading at its window), F free chain, C the stitch's no,");
    Console.WriteLine("  P/B the end count exactly (p/b by its ranks, u where they decide nothing); a ring law (F173's or the complement connection's), where one exists, is named, and 'every N decided'");
    Console.WriteLine("  says every N is decided: below its guard by the letters, from it on by the law; light along X or Y is turned to Z");
    Console.WriteLine("  for the stitch's readers");
    // one line read: what it prints, or why it is refused
    (List<string> Printed, string? Refusal) ReadCell(string[] p)
    {
        try
        {
            var templates = p[0].Split(',').Select(t => t.Split(':')).ToList();
            if (templates.Any(q => q.Length != 2 || q[0].Length == 0 || q[0].Any(c => c is not ('I' or 'X' or 'Y' or 'Z'))))
                throw new ArgumentException("TEMPLATE:COEFFICIENT, letters I X Y Z");
            string jumps = p.Length > 1 ? p[1] : "Z";
            if (jumps.Length == 0 || jumps.Any(c => c is not ('X' or 'Y' or 'Z'))) throw new ArgumentException($"jumps {jumps}: letters X Y Z");
            var cell = new Theodolite.Cell(jumps.Select(j => (LetterCube.LetterMatrix(j), 1L)), null,
                templates.Select(q => (q[0], Enumerable.Range(0, q[0].Length).ToArray(), CellCoefficient(q[1]))));
            string name = p.Length > 2 ? string.Join(" ", p.Skip(2)) : p[0];
            var e = Sieve.Run(name, cell, scMaxN);
            string Describe(Sieve.Pass pass) => $"{pass.Verdict,-8} N from {pass.From}: {pass.Letters}"
                + (pass.BrokenFrom is int bf ? $", broken for every N from {bf}" : "")
                + (pass.Traverse is not null ? ", theodolite" : "")
                + (pass.Free is { } fr ? $", free from {fr.From}" + (fr.Moduli.Count > 0 ? $" off {string.Join(",", fr.Moduli)} | N" : "") : "")
                + (pass.Law is { } lw ? $", {lw.Text}" + (pass.DecidedByLaw ? ", every N decided" : ", not every N decided (a letter below the guard is unread, a rank reading or undecided)") : "");
            var printed = new List<string> { $"  {name} ({jumps})" };
            if (templates.Any(q => q[0].Length > 1 && (q[0][0] == 'I' || q[0][^1] == 'I')))
                printed.Add("    (a template padded with I at an end is read without the padding: on the chain its end placements differ from the padded template's; the ring is the same)");
            printed.Add($"    chain {Describe(e.Chain)}");
            printed.Add($"    ring  {Describe(e.Ring)}");
            return (printed, null);
        }
        catch (Exception ex) when (ex is ArgumentException or FormatException or IndexOutOfRangeException)
        {
            return (new List<string>(), ex.Message);
        }
    }
    // the lines are read on every core, and each is printed in the list's order as soon as it and those before it are read
    foreach (var (p, (printed, refusal)) in scLines.Zip(Sieve.OnEveryCore(scLines, ReadCell)))
    {
        foreach (string line in printed) Console.WriteLine(line);
        if (refusal is null) continue;
        Console.Error.WriteLine($"{string.Join(" ", p)}: {refusal}");
        Environment.ExitCode = 2;
    }
    return;
}

// the sieve: sieve [maxTerms] [maxN] [jumps] [bonds | fields | windows], every cell of a family (by default every bond
// cell of one to maxTerms of the nine two-letter terms, signs ±) through the stitch's local no first, the theodolite's every-N
// reading, the stitch's yes and the end count only on the rest, on the chain and on the ring, the cells read on every core
if (args.Length > 0 && args[0] == "sieve")
{
    int svTerms = 3, svMaxN = 6;
    bool svNumbers = (args.Length < 2 || int.TryParse(args[1], out svTerms)) && (args.Length < 3 || int.TryParse(args[2], out svMaxN));
    string svJumps = args.Length > 3 ? args[3] : "Z";
    string svFamily = args.Length > 4 ? args[4] : "bonds";
    if (!svNumbers || svTerms < 1 || svTerms > 9 || svMaxN < 3 || svMaxN > 10 || svJumps.Length == 0 || svJumps.Any(c => c is not ('X' or 'Y' or 'Z'))
        || svFamily is not ("bonds" or "fields" or "windows"))
    {
        Console.Error.WriteLine("sieve [maxTerms 1..9] [maxN 3..10] [jumps, letters of X Y Z] [bonds | fields | windows], e.g. sieve 3 6 Z");
        Environment.ExitCode = 2;
        return;
    }
    var sieve = new Sieve(new Theodolite(new LetterCube(new World())));
    string svWhat = svFamily switch
    {
        "fields" => $"bond cells of 1 to {svTerms} two-letter terms with every uniform field from X, Y, Z (0, ±1)",
        "windows" => $"cells of 1 to {svTerms} three-site templates (letters at both ends)",
        _ => $"bond cells of 1 to {svTerms} two-letter terms",
    };
    Console.WriteLine($"=== the sieve: {svWhat}, signs ±, jumps {svJumps} on every site, N up to {svMaxN} ===");
    Console.WriteLine("  the fast no first: the stitch's local no (conditions (i) and (iii) of Theorem 2 on short runs, no solve; one jump letter, turned to Z),");
    Console.WriteLine("  then the theodolite's every-N reading, the stitch's yes where it leaves lengths, and the end count (F158) only on the rest, at fixed N.");
    Console.WriteLine("  Letters per N: E read by the theodolite, S/s by the stitch (with / without a reading at its window), F by the free chain,");
    Console.WriteLine("  C broken by the stitch's no (a condition of Theorem 2 fails), P/B palindromic/broken by the end count");
    Console.WriteLine("  exactly (p/b by its ranks, u where they decide nothing).");
    var sw = System.Diagnostics.Stopwatch.StartNew();
    var family = svFamily switch
    {
        "fields" => Sieve.FieldFamily(svTerms, svJumps),
        "windows" => Sieve.WindowFamily(svTerms, svJumps),
        _ => Sieve.BondFamily(svTerms, svJumps),
    };
    var entries = Sieve.RunAll(family, svMaxN);
    foreach (var (geo, pick) in new (string, Func<Sieve.Entry, Sieve.Pass>)[] { ("chain", e => e.Chain), ("ring", e => e.Ring) })
    {
        Console.WriteLine($"  {geo}: " + string.Join(", ", Enum.GetValues<Sieve.Verdict>().Select(v => $"{v} {entries.Count(e => pick(e).Verdict == v)}")));
        Console.WriteLine($"    of the broken, for every N (the stitch's no): {entries.Count(e => pick(e).BrokenEveryN)}");
        Console.WriteLine($"    of the mixed, broken for every N past their last pairing: {entries.Count(e => pick(e).Verdict == Sieve.Verdict.Mixed && pick(e).BrokenFrom is not null)}");
        var lawRead = entries.Where(e => pick(e).Verdict == Sieve.Verdict.Read && pick(e).DecidedByLaw
            && pick(e).Letters.Any(c => c is 'B' or 'b' or 'C') && pick(e).BrokenFrom is null).ToList();
        if (lawRead.Count > 0)
            Console.WriteLine($"    of the read with broken letters, every N decided by a ring law: {lawRead.Count}");
        foreach (var e in lawRead)
            Console.WriteLine($"    Read+law {e.Name,-14} N from {pick(e).From}: {pick(e).Letters}  ({pick(e).Law!.Text})");
        // what stays decided only at the N read: a Read cell with a broken uncovered letter and neither a law nor the
        // stitch's every-N no, and a Broken cell without the every-N no or a law
        var open = entries.Where(e => !pick(e).DecidedByLaw && pick(e).BrokenFrom is null
            && (pick(e).Verdict == Sieve.Verdict.Read && pick(e).Letters.Any(c => c is 'B' or 'b' or 'C')
                || pick(e).Verdict == Sieve.Verdict.Broken)).ToList();
        if (open.Count > 0)
            Console.WriteLine($"    decided only at the N read (read with broken letters, or broken), no law and no every-N no: {open.Count}");
        foreach (var e in open)
            Console.WriteLine($"    {(pick(e).Verdict == Sieve.Verdict.Read ? "Read-open" : "Brok-open"),-8} {e.Name,-14} N from {pick(e).From}: {pick(e).Letters}");
        foreach (var e in entries.Where(e => pick(e).Verdict is Sieve.Verdict.Residue or Sieve.Verdict.Mixed or Sieve.Verdict.Law or Sieve.Verdict.Undecided))
            Console.WriteLine($"    {pick(e).Verdict,-8} {e.Name,-14} N from {pick(e).From}: {pick(e).Letters}"
                + (pick(e).BrokenFrom is int bf ? $"  broken from N = {bf} on" : "")
                + (pick(e).Verdict == Sieve.Verdict.Law ? $"  ({pick(e).Law!.Text})" : ""));
    }
    Console.WriteLine($"  {entries.Count} cells in {sw.ElapsedMilliseconds} ms");
    Console.WriteLine($"    own       (left) : {string.Join(", ", sieve.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", sieve.Inherited)}");
    return;
}

if (args.Length > 0 && args[0] == "theodolite")
{
    int tdN = 3;
    if (args.Length > 1 && !int.TryParse(args[1], out tdN)) tdN = -1;
    if (tdN < 2 || tdN > 6)
    {
        Console.Error.WriteLine("theodolite N: N from 2 to 6");
        Environment.ExitCode = 2;
        return;
    }
    var tdTheodolite = new Theodolite(new LetterCube(new World()));
    Console.WriteLine($"=== the theodolite: site-local mirrors read off the letters, a chain of N = {tdN} (experiments/mirror/THE_CUBE_SITE_BY_SITE.md) ===");
    Console.WriteLine("  a sandwich rho -> A·rho^(T)·B, every site factor diagonal or anti-diagonal, a turn on the letters; every equation");
    Console.WriteLine("  binomial, a product of turns equal to a constant; the answer is the reduced system, never a number.");
    Func<int, IEnumerable<(string, long)>> tdHeis = n => Enumerable.Range(0, n - 1)
        .SelectMany(a => new[] { "XX", "YY", "ZZ" }.Select(b => (new string('I', a) + b + new string('I', n - 2 - a), 1L)));
    Func<Func<int, IEnumerable<(LetterCube.Gauss[,], long)>>, IEnumerable<(int, LetterCube.Gauss[,], long)>> tdEvery =
        perSite => Enumerable.Range(0, tdN).SelectMany(l => perSite(l).Select(j => (l, j.Item1, j.Item2)));
    var tdZ = LetterCube.LetterMatrix('Z');
    var tdX = LetterCube.LetterMatrix('X');
    var tdReadings = new (string, Theodolite.Setting, Theodolite.Relation)[]
    {
        ("Heisenberg, Z dephasing at 1, the Pi-reflection -L - c",
            Theodolite.Setting.Of(tdN, tdHeis(tdN), tdEvery(l => new[] { (tdZ, 1L) })), Theodolite.Relation.Pi),
        ("Heisenberg, loss 4 and gain 1 on every site (one ratio 1/4), the Pi-reflection",
            Theodolite.Setting.Of(tdN, tdHeis(tdN), tdEvery(l => new[] { (LetterCube.Lowering, 4L), (LetterCube.Raising, 1L) })), Theodolite.Relation.Pi),
        ("Heisenberg, loss 2 and X dephasing 1 (the steady state's ratio 1/3), the Pi-reflection",
            Theodolite.Setting.Of(tdN, tdHeis(tdN), tdEvery(l => new[] { (LetterCube.Lowering, 2L), (tdX, 1L) })), Theodolite.Relation.Pi),
        ("Heisenberg, a temperature gradient (loss l + 2, gain 1 on site l), the Pi-reflection",
            Theodolite.Setting.Of(tdN, tdHeis(tdN), tdEvery(l => new[] { (LetterCube.Lowering, (long)(l + 2)), (LetterCube.Raising, 1L) })), Theodolite.Relation.Pi),
        ("the same gradient, the reflection -L^dagger - c",
            Theodolite.Setting.Of(tdN, tdHeis(tdN), tdEvery(l => new[] { (LetterCube.Lowering, (long)(l + 2)), (LetterCube.Raising, 1L) })), Theodolite.Relation.Reflection),
    };
    foreach (var (tdName, tdSetting, tdRel) in tdReadings)
    {
        Console.WriteLine($"  {tdName}:");
        var tdRead = Theodolite.Read(tdSetting, tdRel);
        if (tdRead is null) { Console.WriteLine("    silent: no monomial sandwich (here nothing site-local exists; the pre-check of simulations/framework/diagnostics/cube_reflector.py proves it)"); continue; }
        foreach (var tdLine in tdRead.Lines()) Console.WriteLine($"    {tdLine}");
    }
    Console.WriteLine("  the XY chain, Z dephasing at 1, a copy (a symmetry, the plain all-diagonal group holding the identity left out):");
    var tdXy = Theodolite.Setting.Of(tdN, Enumerable.Range(0, tdN - 1)
        .SelectMany(a => new[] { "XX", "YY" }.Select(b => (new string('I', a) + b + new string('I', tdN - 2 - a), 1L))), tdEvery(l => new[] { (tdZ, 1L) }));
    foreach (var (tdBranch, tdWhat) in new[] { (false, "plain, the turn by X^N"),
                 (true, "transposed, U = Sigma·rho^T·Sigma of docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md") })
    {
        Console.WriteLine($"    {tdWhat}:");
        var tdCopy = Theodolite.Read(tdXy, Theodolite.Relation.Copy, tdBranch);
        if (tdCopy is null) { Console.WriteLine("      silent"); continue; }
        foreach (var tdLine in tdCopy.Lines()) Console.WriteLine($"      {tdLine}");
    }
    Console.WriteLine();
    Console.WriteLine("  every N, a chain of one repeated cell, every open chain at once; the Pi-reflection, both branches:");
    var tdBond = new[] { 0, 1 };
    var tdWindow = new[] { 0, 1, 2 };
    var tdCells = new (string, Theodolite.Cell)[]
    {
        ("Heisenberg, Z dephasing", new Theodolite.Cell(new[] { (tdZ, 1L) }, null, new[] { ("XX", tdBond, 1L), ("YY", tdBond, 1L), ("ZZ", tdBond, 1L) })),
        ("the golden bond XX + XY + YX", new Theodolite.Cell(new[] { (tdZ, 1L) }, null, new[] { ("XX", tdBond, 1L), ("XY", tdBond, 1L), ("YX", tdBond, 1L) })),
        ("the c = 0 window XZY + YZX", new Theodolite.Cell(new[] { (tdZ, 1L) }, null, new[] { ("XZY", tdWindow, 1L), ("YZX", tdWindow, 1L) })),
        ("Heisenberg + DM, D/J = 1/2", new Theodolite.Cell(new[] { (tdZ, 1L) }, null,
            new[] { ("XX", tdBond, 2L), ("YY", tdBond, 2L), ("ZZ", tdBond, 2L), ("XY", tdBond, 1L), ("YX", tdBond, -1L) })),
        ("pure DM", new Theodolite.Cell(new[] { (tdZ, 1L) }, null, new[] { ("XY", tdBond, 1L), ("YX", tdBond, -1L) })),
        ("the golden window XZX + XZY + YZX", new Theodolite.Cell(new[] { (tdZ, 1L) }, null,
            new[] { ("XZX", tdWindow, 1L), ("XZY", tdWindow, 1L), ("YZX", tdWindow, 1L) })),
        ("the hard row XX + XY", new Theodolite.Cell(new[] { (tdZ, 1L) }, null, new[] { ("XX", tdBond, 1L), ("XY", tdBond, 1L) })),
    };
    foreach (var (tdName, tdCell) in tdCells)
    {
        Console.WriteLine($"  {tdName}:");
        var tdTraverse = Theodolite.EveryN(tdCell, Theodolite.Relation.Pi);
        if (tdTraverse is null) { Console.WriteLine("    silent for every N"); continue; }
        foreach (var tdLine in tdTraverse.Lines()) Console.WriteLine($"    {tdLine}");
    }
    Console.WriteLine();
    Console.WriteLine("  every ring, the closed traverse: the turns must come back to themselves after one round, so the reading for");
    Console.WriteLine("  every N is the misclosure, a set of moduli (a missing N is not decided; Read decides it on rings of up to");
    Console.WriteLine("  12 sites); the Pi-reflection, on the plain branch:");
    var tdRatio = new[] { (LetterCube.Lowering, 4L), (LetterCube.Raising, 1L) };
    var tdRings = new (string, Theodolite.Cell)[]
    {
        ("the XY ring, Z dephasing", new Theodolite.Cell(new[] { (tdZ, 1L) }, null, new[] { ("XX", tdBond, 1L), ("YY", tdBond, 1L) })),
        ("pure DM, Z dephasing", tdCells[4].Item2),
        ("pure DM, one ratio 1/4 and a field Z (F137: e^(2i·Phi) = (-1)^N on every ring)",
            new Theodolite.Cell(tdRatio, new[] { ('Z', 1L) }, new[] { ("XY", tdBond, 1L), ("YX", tdBond, -1L) })),
        ("Heisenberg + DM, D/J = 1/2 (the turn (3 + 4i)/5 is no root of unity)", tdCells[3].Item2),
        ("the golden window (F116's router on the ring)", tdCells[5].Item2),
    };
    foreach (var (tdName, tdCell) in tdRings)
    {
        Console.WriteLine($"  {tdName}:");
        var tdClosed = Theodolite.EveryN(tdCell, Theodolite.Relation.Pi, branch: false, closed: true);
        if (tdClosed is null) { Console.WriteLine("    no route closes a ring"); continue; }
        foreach (var tdLine in tdClosed.Lines()) Console.WriteLine($"    {tdLine}");
    }
    Console.WriteLine();
    Console.WriteLine("  WHAT THE TWO BUCKETS SAY. The letters, heights, steps, arrows and moves are the cube's; the equations a");
    Console.WriteLine("  mirror must meet, the reading and every N are the theodolite's own.");
    Console.WriteLine($"    own       (left) : {string.Join(", ", tdTheodolite.Own)}");
    Console.WriteLine($"    inherited (right): {string.Join(", ", tdTheodolite.Inherited)}");
    return;
}

if (args.Length > 0)
{
    Console.Error.WriteLine($"unknown run mode '{args[0]}' (help lists every mode)");
    Environment.ExitCode = 2;
    return;
}

const double gamma = 0.5;
var world = new World();
Console.WriteLine($"empty world (Z-dephasing, no Hamiltonian), gamma={gamma}");
Console.WriteLine($"World.Own (left, the frame): {string.Join(",", world.Own)}");
Console.WriteLine();

foreach (int N in new[] { 2, 3, 4 })
{
    var modes = PauliMode.Enumerate(world, N, gamma).ToList();
    Console.WriteLine($"==== N={N}  ({modes.Count} Pauli-string modes = {1 << N}*sum C(N,k); the superposition basis) ====");

    for (int k = 0; k <= N; k++)
    {
        int count = modes.Count(m => m.K == k);
        string tag = k == 0 ? "  [populations / kernel]"
                   : k == N ? "  [drain]"
                   : k == N - k ? "  [SELF-MIRROR center]" : "";
        Console.WriteLine($"  k={k}: {count,3} modes   rate {-2.0 * gamma * k,5:0.0}   mirror k={N - k}{tag}");
    }

    Console.WriteLine(N % 2 == 0
        ? $"  fold k<->N-k about k=N/2={N / 2}: even N, the self-mirror sector EXISTS (k={N / 2})"
        : $"  fold k<->N-k about k=N/2={(N / 2.0):0.0}: odd N, axis BETWEEN rungs, NO self-mirror sector");

    int kc = (N % 2 == 0) ? N / 2 : (N - 1) / 2;   // central (even) or inner (odd)
    var cells = modes.Where(m => m.K == kc)
                     .GroupBy(m => m.Klein)
                     .OrderBy(g => g.Key.Y).ThenBy(g => g.Key.Z)
                     .Select(g => $"(nY%2={g.Key.Y},nZ%2={g.Key.Z}):{g.Count()}");
    Console.WriteLine($"  superposition / Klein quartering of sector k={kc}: {string.Join("  ", cells)}   [truly = (0,0)]");

    // Grading B (T1): the joint-popcount blocks a number-conserving Hamiltonian respects.
    Console.WriteLine($"  Grading B: {(N + 1) * (N + 1)} joint-popcount blocks (p,q), size C(N,p)*C(N,q):");
    long total = 0;
    for (int p = 0; p <= N; p++)
    {
        var sizes = new List<string>();
        for (int q = 0; q <= N; q++)
        {
            var b = new Block(world, N, p, q);
            total += b.Size;
            sizes.Add($"{b.Size,3}");
        }
        Console.WriteLine($"    p={p}: {string.Join(" ", sizes)}");
    }
    Console.WriteLine($"    sum = {total} = 4^{N}; the (p,p) blocks contain all {1 << N} k=0 population cells, alongside even-k coherences");
    Console.WriteLine();
}

// The special cases as T1 closed forms , adopted, not re-derived (all already Tier-1 in the repo).
Console.WriteLine("==== special cases (T1 closed forms, adopted) ====");
for (int n = 2; n <= 6; n++)
    Console.WriteLine($"  N={n}: F6 Q-edge gain V(N)=1+cos(pi/N) = {1.0 + Math.Cos(Math.PI / n):0.0000}   ceiling g2(K_N)=4/N = {4.0 / n:0.0000}");
Console.WriteLine($"  N=3: minimal EP, Q_EP = 2/g_eff (the whole rate ladder is HD=1 and HD=3)");
Console.WriteLine($"  N=4: self-fold diabolic q_EP = sqrt((-1+sqrt13)/6) = {Math.Sqrt((-1.0 + Math.Sqrt(13.0)) / 6.0):0.0000}  (real q, N=4 only); (2,2) ceiling K_4 = 2-2/sqrt3 = {2.0 - 2.0 / Math.Sqrt(3.0):0.0000}");
Console.WriteLine($"  N=5: diabolics leave the real axis into complex-conjugate pairs (only loud defective EPs remain real)");

// H on: the superposition leaves the integer grid (the on-grid d_total folds are T1, adopted).
Console.WriteLine();
Console.WriteLine("==== H on: the superposition leaves the grid (T1 d_total folds, adopted) ====");
foreach (int n in new[] { 2, 3, 4 })
{
    var bare = Redistribution.Bare(n);
    var grid = Redistribution.OnGrid(n)!;
    var diff = Enumerable.Range(0, n + 1).Select(k => grid[k] - bare[k]).ToArray();
    int off = (1 << (2 * n)) - grid.Sum();
    Console.WriteLine($"  N={n}: bare [{string.Join(",", bare)}]  ->  on-grid [{string.Join(",", grid)}]   diff [{string.Join(",", diff)}]   off-grid {off}");
}
Console.WriteLine("  edges stay N+1 (kernel + drain); even N spikes the center k=N/2; the rest bleeds off-grid (fractional <n_XY>)");

// Clock's own two-hand dial: theta = arctan(Q), Q = J/gamma; for J >= 0, gamma > 0 it is the F95
// angle at c = gamma^2 + J^2, b = gamma (docked in SmokeTests.F95_Theta_Compass_Docks_Onto_F15_And_The_Clock).
Console.WriteLine();
Console.WriteLine("==== Clock's own dial: theta = arctan(Q), Q = J/gamma ====");
foreach (double q in new[] { 0.0, 0.5, 1.0, 2.0, 5.0, 100.0 })
{
    var clk = new Clock(world, j: q, gamma: 1.0);   // J=q, gamma=1 => Q=q
    string mark = q == 0.0 ? "  [J=0: pure decay, F95's double root]" : q >= 100.0 ? "  [large-Q limit]" : "";
    Console.WriteLine($"  Q={clk.Q,5:0.0}: theta = {clk.ThetaDeg,5:0.0} deg{mark}");
}
Console.WriteLine("  the two hands: gamma the radial (decay), J the angular (rotation); for J > 0, gamma -> 0 stops the radial hand and theta -> 90 deg (the pure circle)");
Console.WriteLine("  for J >= 0, gamma > 0 this dial is the F95 compass at c = gamma^2 + J^2, b = gamma; gamma = 0 lies outside F95's b > 0");
double clk1ModeAtTwo = new Clock(world, j: 2.0, gamma: 1.0).ThetaDeg;
Console.WriteLine("  a chain gears it (ClockHandLadderClaim; Takt hand 2 gamma, coherence hand the band edge, at N=2 the pulled pair), at Q = 2:");
foreach (int cn in new[] { 2, 3, 4, 5, 8 })
{
    var chainClk = new Clock(world, j: 2.0, gamma: 1.0, n: cn);
    string held = chainClk.HandsHeld == true ? "" : "  [below Q*(N): not certified as the chain's hand]";
    Console.WriteLine($"    N={cn}: theta = {chainClk.ThetaDeg,5:0.0} deg (one mode: {clk1ModeAtTwo:0.0}){held}");
}

// The survivor: the slowest non-stationary mode (T1 at the Zeno end), regime-dependent.
Console.WriteLine();
Console.WriteLine("==== the survivor: the slowest non-stationary mode (T1 at the Zeno end) ====");
foreach (int n in new[] { 2, 3, 4, 5 })
{
    var xy = new Survivor(world, n);             // the world's XY chain
    var heis = new Survivor(world, n, zz: 1.0);  // with a ZZ term
    string pick = heis.HasHalfFillingSurvivor
        ? $"with ZZ the half filling p={n / 2}, R-odd/X-odd, dark"
        : $"with ZZ the central pair p={n / 2},{n / 2 + 1}, tied by X^N";
    Console.WriteLine($"  N={n}: low-Q XY: {(xy.FillingDegenerate ? "every filling tied" : "the half its only filling")}, {pick};  XY full-L handover Q_h={xy.HandoverQ!.Value:0.00000} to the (0,1) band edge; SE EP Q*={xy.Qstar!.Value:0.000000}");
}
Console.WriteLine("  Q_h and Q* coincide at N=2,3; the N=4,5 handover readings are rounded and precede the EP.");

// R-parity and mod-4 (T1): the even/odd EP behaviour and the N=3-mod-4 amplification.
Console.WriteLine();
Console.WriteLine("==== R-parity & mod-4 (T1) ====");
foreach (int n in new[] { 3, 4, 5, 6 })
{
    bool epSplits = n % 2 == 1;     // odd N: EP splits by R-parity; even N: isospectral
    bool amplifies = n % 4 == 3;    // self-Pi SE mode R-odd at N=3 mod 4 -> amplifies
    Console.WriteLine($"  N={n}: {(epSplits ? "EP SPLITS by R-parity (sigma+ != sigma-)" : "EP isospectral (sigma+ = sigma-, no split)")};  " +
                      $"mod-4: {(amplifies ? "self-Pi SE mode R-odd, amplifies (~2.2x)" : "non-amplifying")}");
}
Console.WriteLine("  the coupling never mixes coherences whose flipped site is even with those whose flipped site is odd; even N: the mirror exchanges the two kinds -> same singular values; odd N: it keeps them apart -> split (measured at N=3, 5)");

// F-registry closed forms, adopted verbatim (J=1).
Console.WriteLine();
Console.WriteLine("==== F-registry closed forms (adopted verbatim, J=1) ====");
foreach (int n in new[] { 3, 4, 5 })
{
    Console.WriteLine($"  N={n}: F2  omega_k=4J(1-cos(pi k/N))   = [{string.Join(", ", Formulas.F2_Dispersion(n, 1.0).Select(x => x.ToString("0.00")))}]");
    Console.WriteLine($"        F2b E_k=2J cos(pi k/(N+1))       = [{string.Join(", ", Formulas.F2b_SingleExcitation(n, 1.0).Select(x => x.ToString("0.00")))}]");
}
Console.WriteLine($"  F1 residuals (N=4, gamma=0.5: sg=2, sg2=1): T1 at M's defining shift sigma = Sigma gamma_Z ||M(T1)||^2 = {Formulas.F1_T1Residual(4, 2.0, 1.0):0.0}, at T1's own centre sigma + sg/2 it drops by 4^N sg^2 to {Formulas.F1_T1Residual(4, 2.0, 1.0) - Math.ScaleB(2.0 * 2.0, 2 * 4):0.0} = 4^(N-1)*3*sg2; depol centered at sigma = sg ||M(depol)||^2 = {Formulas.F1_DepolResidual(4, 2.0, 1.0):0.0}");
Console.WriteLine($"  F2b-corollary coherence hand omega_mem=2J cos(pi/(N+1)): N=3,4,5 = {Formulas.OmegaMem(3, 1, 0):0.000}, {Formulas.OmegaMem(4, 1, 0):0.000}, {Formulas.OmegaMem(5, 1, 0):0.000}  (sqrt2, phi, sqrt3)");
Console.WriteLine($"  SE-EP Q*(N): exact N=2,3 = {Formulas.Qstar(2):0.000}, {Formulas.Qstar(3):0.000}; numerical table N=4,5 = {Formulas.Qstar(4):0.000000}, {Formulas.Qstar(5):0.000000}  (asymptotic slope 2/pi)");
foreach (int n in new[] { 3, 4, 5 })
{
    var (mn, mx, bw) = Formulas.F3_RateBounds(n, 0.5);
    Console.WriteLine($"  N={n}: F3 Heisenberg generic band above Q*_gap min={mn:0.0}/max={mx:0.0}/bw={bw:0.0}  F4 kernel={Formulas.F4_KernelDim(n)}  F5 depol-err={Formulas.F5_DepolError(n, 0.5):0.000}  F23 XOR-frac={Formulas.F23_XorFraction(n):0.0000}  F50 w1-deg={Formulas.F50_Weight1Degeneracy(n)}");
}
Console.WriteLine($"  F33 N=3 rates (g=0.5, J/g->inf limit; rungs 0,2g,4g,6g exact at every J) = [{string.Join(", ", Formulas.F33_N3Rates(0.5).Select(x => x.ToString("0.000")))}]  (<n_XY>=1, 4/3, 5/3)");
foreach (int n in new[] { 3, 4, 5 })
{
    var (qmax, qmin, qmean, qspread) = Formulas.F7_QSpectrum(n, 1.0, 0.5);
    Console.WriteLine($"  N={n}: F7 Q max/min/mean/spread = {qmax:0.00}/{qmin:0.00}/{qmean:0.0}/{qspread:0.00}");
}
Console.WriteLine($"  F8 range/centre law (N=4,g=0.5): full-width={Formulas.F8_DecayLaw(4, 0.5).FullWidth:0.0}, centre={Formulas.F8_DecayLaw(4, 0.5).Centre:0.0}, ratio=2 (not mode classes)");
Console.WriteLine($"  F12 single-qubit crossing t*/T2 = {Formulas.F12_CrossingFraction} = -ln(x), x^3+x=1/2");
Console.WriteLine($"  F16 fold R=C(Psi+R)^2, boundary CPsi={Formulas.F16_FoldBoundary} (Mandelbrot u->u^2+c)");
Console.WriteLine($"  F25 CPsi Bell+ Z-deph: crossing f*={Formulas.F25_CrossingF}, K_Z={Formulas.F25_K};  F27 K_X=K_Y=ln2/8={Formulas.F27_KX:0.0000}, K_depol={Formulas.F27_KDepol}");
Console.WriteLine($"  F15 theta compass at CPsi=0.5: {Formulas.F15_ThetaDeg(0.5):0.0} deg (0 at the 1/4 crossing)");
Console.WriteLine($"  F34 qubit necessity: d^2-2d=0 -> d in {{{string.Join(", ", Formulas.F34_QubitNecessity())}}} (d=0 nothing, d=2 the qubit, the polarity root)");
Console.WriteLine($"  D1 BW=8J cos(pi/N) (N=4,J=1) = {Formulas.D1_Bandwidth(4, 1.0):0.000} -> 8J at large N");
Console.WriteLine($"  D4 crossing rhs (d-1)/2: d=2 -> {Formulas.D4_CrossingRhs(2):0.0}, d=4 -> {Formulas.D4_CrossingRhs(4):0.0}");
Console.WriteLine($"  D6 gap=2g={Formulas.D6_Gap(0.5):0.0}, ln(4^N)/gap (N=4) = {Formulas.D6_MixingTime(4, 0.5):0.00}, the time at which e^(-gap t) = 4^(-N) (both above Q*_gap(N) only);  F38 Pi^2=(-1)^(nY+nZ)=X^N (order 4)");
Console.WriteLine($"  F18 fold threshold Sg_crit/J: product={Formulas.F18_FoldThresholdProduct} (N-flat over N=2..5), "
                  + $"GHZ={Formulas.F18_FoldThresholdBellN2} at N=2 only; "
                  + $"CPsi(0)=1/(2^N-1) clears 1/4 nowhere else (N=3: {Formulas.F18_GhzInitialCPsi(3):F5})");
Console.WriteLine($"  F36/F37 neural (conditional): involution Q, scalar s, Q J Q^-1 + J + 2s I = 0; full-complex pairing mu+mu'=-2s; full C. elegans chemical matrix fails support gate (253 nonempty E vs 18 I)");
Console.WriteLine($"  F61 bit_a parity Pi^2_X=Z^N=(-1)^(nX+nY)=(-1)^k (the k-parity H conserves); F63 [L,Pi^2]=0 (conserved, all N)");
Console.WriteLine($"  F39 det(Pi)=(-1)^(N 4^(N-1)): N=1->{Formulas.F39_DetPi(1)}, N>=2->{Formulas.F39_DetPi(4)};  F41 t_Pi=pi/(4J sin^2(pi/2N)) (N=4) = {Formulas.F41_PalindromicTime(4, 1.0):0.000}");
Console.WriteLine($"  F49 cross-term R(N)=sqrt((N-2)/(N 4^(N-1))): N=2,3,4 = {Formulas.F49_CrossTerm(2):0.000}, {Formulas.F49_CrossTerm(3):0.0000}, {Formulas.F49_CrossTerm(4):0.0000} (0, 1/sqrt48, 1/sqrt128);  F49b ||L_Dc||^2=g^2 4^N N (N=4,g=0.5) = {Formulas.F49b_CenteredDissipatorNormSq(4, 0.5):0.0}");
Console.WriteLine($"  F49c shadow-crossing R(N)=sqrt((N-1)/(N 4^(N-1))): N=3,4 = {Formulas.F49c_CrossTermCrossing(3):0.0000}, {Formulas.F49c_CrossTermCrossing(4):0.0000}");
Console.WriteLine($"  F55 K_death=ln10={Formulas.F55_KDeath:0.000} (99% absorption, above Q*_gap(N)); immortal modes=N+1={Formulas.F55_ImmortalModes(4)} (N=4);  F56 asymptotic cusp K(eps=1e-4,tol=1e-12) = {Formulas.F56_CriticalSlowingAsymptotic(1e-4, 1e-12):0.000}");
Console.WriteLine($"  F57 Bell+ dwell prefactor K_dwell/delta = {Formulas.F57_DwellPrefactorBell} (gamma-independent)");
Console.WriteLine($"  F60 GHZ_N CPsi(0)=1/(2^N-1): N=2,3,4,5 = {Formulas.F60_GhzCPsi0(2):0.000}, {Formulas.F60_GhzCPsi0(3):0.000}, {Formulas.F60_GhzCPsi0(4):0.000}, {Formulas.F60_GhzCPsi0(5):0.000} (<1/4 for N>=3)");
Console.WriteLine($"  F62 W_N CPsi(0)=2(N^2-4N+8)/(3N^3): N=2,3,4 = {Formulas.F62_WstateCPsi0(2):0.000}, {Formulas.F62_WstateCPsi0(3):0.000}, {Formulas.F62_WstateCPsi0(4):0.000};  F59 prefactor(W0=1/2,k=2,W2=0.371) = {Formulas.F59_DwellPrefactor(2, 0.5, 0.3709):0.000}");
Console.WriteLine($"  F63 [L,Pi^2]=0, 4 blocks dim 4^(N-1)={Formulas.F63_BlockDim(4)} (N=4); conserved/sector (even,odd) N=4 = {Formulas.F63_ConservedPerSector(4)}");
Console.WriteLine($"  F65 uniform open XY, endpoint Z-dephasing: first-order alpha_k/gamma0 = (4/(N+1))sin^2(k pi/(N+1)): N=3 = [{string.Join(", ", Formulas.F65_SingleExcitationRates(3).Select(x => x.ToString("0.000")))}], N=5 = [{string.Join(", ", Formulas.F65_SingleExcitationRates(5).Select(x => x.ToString("0.000")))}]");
Console.WriteLine($"  F65 Niven, physical N>=2: rational iff N in {{2,3,5}} (N=4 golden-irrational); F66 uniform XY endpoint-B pole multiplicity N+1 = {Formulas.F66_PoleMultiplicity(4)} (N=4)");
Console.WriteLine($"  F68 partner rate alpha_p=2g0-alpha_b (g0=0.05, alpha_b=0.0138) = {Formulas.F68_PartnerRate(0.0138, 0.05):0.0000};  F69 GHZ3+W3 optimum pair-CPsi(0) = {Formulas.F69_N3Optimum:0.000} (ratio {Formulas.F69_RatioToQuarter} to 1/4, irreducible sextic)");
Console.WriteLine($"  F70 k-local sees |dN|<=k (single-site<=1, pair<=2); F71 c1 components=floor(N/2)={Formulas.F71_C1IndependentComponents(5)} (N=5), R|psi_k>=(-1)^(k+1) [k=1->{Formulas.F71_ReflectionParity(1)}, k=2->{Formulas.F71_ReflectionParity(2)}]");
Console.WriteLine($"  F98 Dicke asymptote (N+2)/(4(N+1)): N=4,6,8 = {Formulas.F98_DickeAsymptote(4):0.000}, {Formulas.F98_DickeAsymptote(6):0.000}, {Formulas.F98_DickeAsymptote(8):0.000} (-> 1/4)");
Console.WriteLine($"  F121 qudit palindrome paired(d,N)/d^2N: d=2,N=2 = {Formulas.F121_PairedCeiling(2, 2)}/16 (full); d=3,N=2 = {Formulas.F121_PairedCeiling(3, 2)}/81 (partial, d^2-2d=0 re-seen)");
Console.WriteLine($"  F122 ceiling g2: K_5=4/N={Formulas.F122_CompleteCeiling(5):0.000}, star_6=4/(N-1)={Formulas.F122_StarCeiling(6):0.000}, K_4=2-2/sqrt3={Formulas.F122_K4Ceiling():0.000}, ring(1,1) N=5={Formulas.F122_RingCommutant(5):0.000}");
Console.WriteLine($"  F85 k-body trichotomy c(term) in {{0,1,2}}: YY->{Formulas.F85_FrobeniusFactor("YY")}, XY->{Formulas.F85_FrobeniusFactor("XY")}, YZ->{Formulas.F85_FrobeniusFactor("YZ")}, YYY->{Formulas.F85_FrobeniusFactor("YYY")} (n_YZ=3 yet c=1); Pi^2-odd count k=2,3,4 = {Formulas.F85_Pi2OddCount(2)}, {Formulas.F85_Pi2OddCount(3)}, {Formulas.F85_Pi2OddCount(4)}; ||M||^2/term = 4c ||H||^2 2^N");
Console.WriteLine($"  F97 cardioid c(phi)=z*(1-z*), |z*|=1/2: cusp c(0)={Formulas.F97_Cardioid(0).Real:0.00} (the F16 boundary), tail c(pi)={Formulas.F97_Cardioid(Math.PI).Real:0.00}, top c(pi/2)={Formulas.F97_Cardioid(Math.PI / 2).Real:0.00}+{Formulas.F97_Cardioid(Math.PI / 2).Imaginary:0.00}i");
Console.WriteLine($"  F124 band-edge invariant ||M||_F^2 + lambda_min = 2: N=4 -> {Formulas.F124_FrobeniusNormSq(4):0.0000} + {Formulas.F124_SpectralFloor(4):0.0000}; E = the F65 k=1 rung; E(N+1)^3 -> 4pi^2 = {4 * Math.PI * Math.PI:0.00}");
Console.WriteLine($"  F74 chromaticity at J=0: c(n,N)=min(n,N-1-n)+1 distinct rates, ladder 2g0*{{1,3,..,2c-1}}; N=8 row c(0..7) = {string.Join(",", Enumerable.Range(0, 8).Select(nn => Formulas.F74_Chromaticity(nn, 8)))} (pinned by direct pair enumeration in tests)");
Console.WriteLine($"  F94+F96 Born-deviation table (|0+0+>, N=4 Heisenberg ring, pair (0,2); setup-specific): Delta_00 = +(4/3)Q^2K^3, Delta_01 = Delta_10 = {Formulas.F96_SubdominantSlopeSingle():0.000}K, Delta_11 = {Formulas.F96_SubdominantSlopeDouble():0.000}K; qudit c(d)=4(d+2)(d-1)/(3d^2): c(3)={Formulas.F94_QuditCoefficient(3):0.000}, peak c(4)={Formulas.F94_QuditCoefficient(4):0.000} (sym3/sym5 recomputed exactly in tests)");
Console.WriteLine($"  F72 site-purity block split: Tr(rho_i^2) = 1/2 + z^2/2 (DD, DeltaN=0) + (x^2+y^2)/2 (CC, |DeltaN|=1), no cross term, |DeltaN|>=2 invisible to a site; e.g. (x,y,z)=(0.6,0,0.8) -> {Formulas.F72_SitePurity(0.6, 0, 0.8):0.000} (pinned on an all-sector dense rho at N=5 in tests)");
Console.WriteLine($"  F73 spatial-sum closure on the vac-SE probe: sum_i 2|(rho_i)_01|^2 = (1/2)e^(-4g0t) exactly, H-blind (F74's n=0 mono-chromatic end); g0=0.05, t=20: {Formulas.F73_SpatialSumClosure(0.05, 20):0.000000e+0} (Restless-pinned in tests: XY, XXZ, ring)");
Console.WriteLine($"  F75 mirror-pair MI = 2h(p)-h(2p) (Bell ceiling 2 bits at p=1/2); MM(0) bonding: (5,2)={Formulas.F75_MirrorPairSum(5, 2):0.000}, (7,4)={Formulas.F75_MirrorPairSum(7, 4):0.000}, (11,6)={Formulas.F75_MirrorPairSum(11, 6):0.000} (even k, noded centre, wins)");
Console.WriteLine($"  F77 MM(0) saturation: 1 + 3/(4(N+1)ln2), rescaled limit {Formulas.F77_RescaledDeviationLimit():0.0000}; closed form at N=101: {Formulas.F77_MMSaturation(101):0.00000} (exact best-k F75 sum pinned in tests)");
Console.WriteLine($"  F76 dephasing envelope lambda=e^(-4g0t): MM(t)/MM(0) at g0=0.05, t=0.1: (5,2)={Formulas.F76_Envelope(5, 2, 0.05, 0.1):0.000}, (13,4)={Formulas.F76_Envelope(13, 4, 0.05, 0.1):0.000}; the 0.93 is the g0 signature ({Formulas.F76_Envelope(5, 2, 0.025, 0.1):0.000} at g0=0.025, {Formulas.F76_Envelope(5, 2, 0.10, 0.1):0.000} at 0.10)");
Console.WriteLine($"  F95 theta-compass arctan(sqrt(c/b^2-1)) above the double root c = b^2 (b > 0); at b = 1/2 (threshold c = 1/4) it is F15 for every c >= 1/4; Lindblad face c = g^2 + J^2, b = g: at J=1, g=0.5 (Q=2) F95 = {Formulas.F95_Theta(0.25 + 1.0, 0.5) * 180 / Math.PI:0.0} deg = the clock ({new Clock(world, 1.0, 0.5).ThetaDeg:0.0} deg)");
Console.WriteLine($"  F99 five canonical angles, alpha=sin^2/2: 0/30/45/60/90 deg -> {Formulas.F99_Alpha(0):0.000}, {Formulas.F99_Alpha(Math.PI / 6):0.000}, {Formulas.F99_Alpha(Math.PI / 4):0.000}, {Formulas.F99_Alpha(Math.PI / 3):0.000}, {Formulas.F99_Alpha(Math.PI / 2):0.000} (the Pi2 dyadic ladder); c^2(45deg) = 1+sqrt2 = {Formulas.F99_DickeWeightSq(Math.PI / 4):0.000} (the silver ratio)");
Console.WriteLine($"  F88b Pi^2-odd/memory anchors alpha: mirror(6;2,4)={Formulas.F88b_Alpha(6, 2, 4):0.0}, K-int(6;3,4)={Formulas.F88b_Alpha(6, 3, 4):0.000} (=F98: {Formulas.F98_DickeAsymptote(6):0.000}), generic(7;1,3)={Formulas.F88b_Alpha(7, 1, 3):0.0}; GHZ (HD=N) = {Formulas.F88b_Pi2OddInMemory(4, 0, 4, 4):0.0} (Pi^2-classical); Dicke alpha_total(gamma=1/2) = {Formulas.F88b_DickeAlphaTotal(0.5):0.000}");

// (the 4^N Pauli-string enumeration now lives in PauliMode.Enumerate, shared with the tests)
