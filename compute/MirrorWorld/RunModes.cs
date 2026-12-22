namespace MirrorWorld;

// The run modes, one line each: what `help` prints and what an unknown mode points to. Program.cs dispatches by a
// chain of top-level ifs, not by this table, so RunModesTests holds the two against each other: every mode Program.cs
// answers has a line here, and every line here names a mode Program.cs answers.
public static class RunModes
{
    // Name: what follows `--` (two words for a sub-mode, "" for the run with no mode); Arguments: [x] optional, A | B one
    // of two forms; Line: what the mode prints, in one line.
    public sealed record Mode(string Group, string Name, string Arguments, string Line)
    {
        public string Usage => string.Join(" ", new[] { Name.Length == 0 ? "(no mode)" : Name, Arguments }.Where(s => s.Length > 0));
    }

    const string Own = "A setting of one's own: one line N BONDS RATES [JUMP [STRINGS]], or @FILE with one per line";
    const string Instruments = "The instruments, demonstrated";
    const string Objects = "The closed-form objects";
    const string Engine = "The running engine";
    const string Access = "The access layer";

    public static IReadOnlyList<Mode> All { get; } = new Mode[]
    {
        new("", "", "", "the full sober run: the closed-form base"),
        new("", "help", "", "this list"),

        new(Own, "sextant decide", "N BONDS RATES [JUMP [STRINGS]] | @FILE", "does the spectrum pair, by which reader; its sectors (instruments/SEXTANT.md)"),
        new(Own, "theodolite read", "N BONDS RATES [JUMP [STRINGS]] | @FILE", "every way it reads, the silences named (instruments/THEODOLITE.md)"),
        new(Own, "endcount read", "N BONDS RATES [JUMP [STRINGS]] | @FILE", "Pauli jumps: the two ends counted (F158), the reading (instruments/ENDCOUNT.md)"),
        new(Own, "carrier", "N BONDS RATES [JUMP [STRINGS]] | @FILE", "Pauli jumps: the end count's bounds and, where near = far = 1, the carrier"),

        new(Instruments, "lettercube", "[N]", "LetterCube: points, heights, steps, arrows, moves (instruments/LETTERCUBE.md)"),
        new(Instruments, "sextant", "[N]", "Sextant: the cube's moves asked of three settings; the search; the intertwining"),
        new(Instruments, "sextant tilted", "[N] [TRIALS] [SEED]", "F138's bond classes read off the letters against the decision, over random draws"),
        new(Instruments, "theodolite", "[N]", "Theodolite: site-local mirrors as binomial systems, every N on chains and rings"),
        new(Instruments, "sieve", "[TERMS] [MAXN] [JUMPS] [bonds | fields | windows]", "Sieve: a family of cells, fast no and every-N readers first, end count last"),
        new(Instruments, "sieve cells", "MAXN TEMPLATES [JUMPS] [NAME] | MAXN @FILE", "the sieve on cells of one's own, chain and ring (instruments/SIEVE.md)"),
        new(Instruments, "endcount", "[N]", "EndCount: the palindrome as a count of the spectrum's two ends (F158)"),
        new(Instruments, "endcount sweep", "[N] [TOPOLOGY] [OUT.csv] [OPTIONS]", "EndCount over every dephasing and field pattern of the twoend family, as CSV"),
        new(Instruments, "endcount f138", "M0 M1 M2 [OUT.csv] [chain | complete]", "EndCount on F138's three-site grid at three field magnitudes, CSV and tally"),
        new(Instruments, "carrier", "", "Carrier: the census's far elements, their heights, turns and sheets"),

        new(Objects, "pixel", "", "Pixel: the one-seat pages that give each of the three lights a clear answer"),
        new(Objects, "mirror", "[N]", "Mirror: the fold lattice, legs exact, orbits, the price; N > 8 past the wall"),
        new(Objects, "group", "[N]", "MirrorGroup, AntilinearTriangle: the D4 of signed permutations, its double"),
        new(Objects, "klein", "[N]", "ParameterKlein: the V4 on each parameter axis, shared diagonal blocks"),
        new(Objects, "sorting", "[N]", "OrderSorting: the order-sorting law (F131 Theorem A)"),
        new(Objects, "gammafold", "[N]", "GammaFold: L_anti(g) = L(-g) - 2*sigma*Id, the price veil, the per-site turns"),
        new(Objects, "hardness", "", "Hardness: the F87 bloc without a spectrum"),
        new(Objects, "router", "", "Router: the golden and metallic ceiling router (F116)"),
        new(Objects, "seed", "[MAXN]", "Seed: the within-block endpoint-nullity surplus, N = 3 to MAXN, no eigensolver"),
        new(Objects, "collision", "[MAXN]", "LevelCollision: exact equal-level triples and families, combs n = 5 to MAXN"),
        new(Objects, "gap", "[COMB]", "CollisionGap: the collision gap (F161) at the comb n = COMB, rung by rung"),
        new(Objects, "cyclotomy", "[MAXN]", "Cyclotomy: the turn fractions of path and ring, N = 2 to MAXN"),
        new(Objects, "divisor", "[MAXN]", "Divisor: the frozen value (F140), N = 3 to MAXN, and past the wall to N = 20"),
        new(Objects, "atmosphere", "[N]", "Atmosphere: the mirror's price under co-varying watchings"),
        new(Objects, "atmosphere gallery", "OUT.json", "the data behind the gallery's two Atmosphere images"),
        new(Objects, "blind", "[N]", "BlindSeat: what one watched seat cannot touch, past the wall to N = 200"),
        new(Objects, "greyroom", "[N] [ring]", "GreyRoom: each block's room against the ladders' C(N, k) (F171)"),
        new(Objects, "witness", "", "Witness: the record reading (F135, F136)"),
        new(Objects, "crack", "[N] [U | P/Q]", "Crack: the ring's cracked wrap bond, solved (F160)"),
        new(Objects, "neural", "", "F36/F37: the conditional matrix identity; FlavorSplit's C4 ring blocks"),

        new(Engine, "grow", "", "Field: the empty world splits (rules 1 to 3)"),
        new(Engine, "live", "[N] [TOPOLOGY]", "Restless: the living world, novelty born from structure"),
        new(Engine, "cone", "[N]", "Cone: the single-excitation light cone at large N"),
        new(Engine, "spread", "[N]", "the ballistic to diffusive crossover, the memory cut validated"),
        new(Engine, "regime", "[N]", "how alive at each Q = J/gamma (the clock)"),
        new(Engine, "seeds", "[N]", "the palindrome p <-> N-p, in the seed"),
        new(Engine, "topo", "[N]", "the block cut is topology-invariant; the dynamics is not"),
        new(Engine, "scale", "", "the complexity wall and the block cut, across N"),
        new(Engine, "anti", "[N]", "the anti-watched world, the world read through X^N"),
        new(Engine, "concentrator", "[N]", "Concentrator: the site-resolved watching, by RK4; 9 is past the wall"),
        new(Engine, "lattice", "[N]", "Lattice: the bridged lattice of worlds, the Klein V4 of watchings run"),
        new(Engine, "walk", "[N] [DELTA]", "WalkTime: the coupling-defect walk-time step"),
        new(Engine, "walk decode", "", "WalkTime read backwards: the front letters, the decoder"),
        new(Engine, "warble", "[N] [DELTA]", "Warble: the cracked ring, every pair split by 4*delta*J/N"),

        new(Access, "doubleslit", "", "DoubleSlit: the double slit as Field at N = 1"),
        new(Access, "cat", "[N]", "Cat: Schrodinger's cat as Field at N"),
        new(Access, "spooky", "", "SpookyAction: the two-site middle of the triptych"),
    };

    // The list as printed: the groups in order, the usage in a column and the line beside it, or below it when the
    // usage is longer than the column.
    public static IEnumerable<string> Lines()
    {
        const int column = 36;
        yield return "MirrorWorld: dotnet run --project compute/MirrorWorld -- MODE [ARGUMENTS]   ([x] optional, in order; A | B one of these)";
        string? group = null;
        foreach (var m in All)
        {
            if (m.Group != group)
            {
                group = m.Group;
                yield return "";
                if (group.Length > 0) yield return group;
            }
            if (m.Usage.Length <= column) yield return $"  {m.Usage.PadRight(column)}  {m.Line}";
            else
            {
                yield return $"  {m.Usage}";
                yield return $"  {new string(' ', column)}  {m.Line}";
            }
        }
        yield return "";
        yield return "The setting line (sextant decide, theodolite read, endcount read, carrier). BONDS: TEMPLATE:INTEGER,... each";
        yield return "  template on every window of the open chain (one letter: a field on every site; N letters: that one string).";
        yield return "  RATES: one entry per site, one integer per jump kind joined by '/'. JUMP: loss, gain, X, Y or Z, several joined";
        yield return "  by '+', each on every site where its rate is not 0; left out, loss for sextant decide and Z for the others.";
        yield return "  STRINGS: jump strings TEMPLATE:RATE,... rho -> J·rho·J, each template on every window as in BONDS; the";
        yield return "  sodium nucleus on two sites: 1/1,0/0 X+Y ZZ:9,ZX:3,ZY:3, with XI and YI among the one-site jumps.";
        yield return "The sieve's JUMPS: jump letters written together, such as Z or XZ.";
        yield return "Instrument pages: compute/MirrorWorld/instruments/.";
    }
}
