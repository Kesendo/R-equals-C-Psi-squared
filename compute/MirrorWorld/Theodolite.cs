namespace MirrorWorld;

using static MirrorWorld.LetterCube;
using BigInteger = System.Numerics.BigInteger;

// The theodolite (built 2026-10-20 beside experiments/mirror/THE_CUBE_SITE_BY_SITE.md and its Python twin
// simulations/framework/diagnostics/cube_letters.py; the name is Tom's). Why the name: a surveyor sets a theodolite up
// at one station after another along a traverse and reads two angles at each. This object reads, site by site, a
// mirror of the generator that is a product over the sites: at every site a turn about Z and a thermal weight (an
// imaginary turn), and from site to site the shape of the traverse, straight (one map on every site), a fixed
// deflection (the map turned by the same angle from station to station, the way a curve is staked out), or repeating.
//
// What it reads. A sandwich E(rho) = A·rho^(T)·B with A and B products over the sites and every site factor monomial:
// diagonal, diag(1, x), or anti-diagonal, [[0, x], [1, 0]]. On the letters such a factor is a pure turn: it multiplies
// sigma^+ by a power of its turn x or swaps sigma^+ and sigma^-, and keeps or flips Z. So every condition the mirror
// must meet is binomial, a product of turns equal to a constant read off the rates and the couplings (Binomials):
//   per site      E_l·L_l° = T(L_l°)·E_l, with T(M) = -M for the Pi-reflection -L - c, -M^dagger for the
//                 reflection -L^dagger - c and M for a copy (E·L = L·E, a symmetry), from the site's heights,
//                 arrows and field;
//   per support   A_S·h_S^(T)·A_S^-1 = s·h_S and B_S^-1·h_S^(T)·B_S = s·h_S, the left and the right factor apart,
//                 s = -1 for (Pi, plain), (reflection, transposed) and (copy, transposed) and +1 otherwise: the
//                 Hamiltonian part of the sector split, exactly, since a bond's terms are traceless on every site and
//                 no constant enters. A copy's bonds read like a reflection's (-L_H^dagger = L_H for a Hermitian H);
//                 only its sites differ.
//   per jump support  E_S·D_S = T(D_S)·E_S, D_S the sum of rate·(rho -> J·rho·J) over the jump strings (Pauli strings
//                 on two or more sites, StringJumps) whose support is exactly S: two-sided on every site of S where
//                 the terms of H are one-sided, so it never mixes with them or with the site tables, and every entry
//                 is one or two monomials, the left and the right turns in one equation (JumpSupportEquations). It
//                 reads the sodium nucleus (experiments/nmr/ONE_NUCLEUS_TWO_BASES.md, the count read by the Theodolite):
//                 each pairing of F158's count there, without the ZZ jump the sodium page's S = ZZ·rho^T and,
//                 between two settings, F167's chain onto -L - c of the chain with its J0 rates reversed
//                 (SodiumChainMirrorLadderClaim).
// The plain all-diagonal copies are left out: they form a group holding the identity, which the solver would return, so
// a copy's silence, site-local or in a turned frame, means no copy outside that group, not no symmetry (the turns about
// Z and the moves by Z^N, the turn rho -> Z^N·rho·Z^N, MirrorGroup.AdZ, and the shift rho -> rho·Z^N, are in the group
// left out). They are left out in a turned frame too (ReadRotated, ReadSectors), where they show with other kinds: a
// copy read there is one some of whose solutions lie outside the group (Binomials.Implies decides it), and that frame's
// own diagonal copies, turns about X or Y, are read; a sector reading is read up to its per-sector scalars, which on a
// control whose letter X or Y is carried onto Z are the turns about that letter, copies there that are never read. The
// dephasing's own flow at imaginary time, the cell map |a><b| -> w^popcount(a xor b)·|a><b| with |w| = 1, is a sandwich
// only at w = ±1, since per site the multiplier [[1, w], [w, 1]] is a product alpha_a·beta_b only when w² = 1: the
// identity and the turn by Z^N, which is that flow at gamma·t = i·pi/2 (docs/THE_ONE_SQUARE.md §7). The first copy read
// so is U = Sigma·rho^T·Sigma on the XY chain, Sigma the sign on every second site, the involution
// docs/proofs/PROOF_DEPHASING_FRONT_RENEWAL.md splits the block (1, 1) by.
// A reading is the reduced binomial system with the kinds of the factors; it never holds a number. On a chain built
// from one repeated cell the same equations with a step per site, x_l = x_0·r^l and y_l = y_0·s^l, read every length
// at once: two positions of a window fix the step, so a traverse holds on every open chain. Uniform: one map on every
// site. Turned: the map turned about Z by an angle from site to site, z with |z| = 1, pinned by z^k = Num/Den with
// |Num| = |Den|. Periodic: kinds and turns repeating with a period p. Stepped: the turns step, but no turn of the map
// carries one site onto the next. Closed (EveryN with closed): the cell's rings instead of its chains, the closed
// traverse, where the turns must come back to themselves after one round; the answer for every N is a set of moduli,
// the routes it reads closing the ring of N sites at least when one of them divides N, a missing N left undecided
// (ClosedTraverse).
//
// Relabelled (ReadRelabelled): the sandwich after a permutation P_pi of the sites, E·P_pi, for every pi that carries
// the setting's supports onto themselves (on a chain the reversal, on a ring its rotations and reflections). P_pi
// changes no string's letter counts and so no height; it moves each site's table to its image, and a reflection turns
// the letters of a bond's string around (XY on (l, l+1) becomes YX), so the same binomial reading, asked between the
// relabelled setting and the setting itself, decides it. It reads, under loss alone, a bond with ZZ and s, a, w all
// nonzero at rates the reversal keeps: the reversal times a uniform turn, then S_XY
// (experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md).
//
// Sectors (ReadSectors): an unwatched site where H uses exactly one letter other than I (so H conserves it) is a control: turned onto Z, its bit is a number H never changes, so H = sum over the controls' bits sigma of
// |sigma><sigma| ⊗ H_sigma, and a bond to a control is a field on its neighbour whose sign the bit sets
// (docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md Theorem 4). The sandwich may then depend on the bits: A =
// sum_sigma |pi_A(sigma)><sigma| ⊗ A_sigma and B likewise, every A_sigma, B_tau a product of monomial factors on the
// other sites with their own turns x_l.sigma, y_l.tau, each site's kind the same in every sector, the controls kept
// or flipped. No dissipator touches a control,
// so L is a sum of blocks (sigma, tau), each a generator on the other sites with H_sigma on the ket and H_tau on the
// bra, and every block is read site by site as above: a site's table with one field on the ket and another on the bra,
// a support's left equation with the ket's Hamiltonian and its right one with the bra's. The blocks' constants (the
// terms on the controls alone) must agree with the relation: e_sigma - e_tau the same on the target block for a
// reflection or a copy, its negative for the Pi-reflection. It reads -3XY with fields -2X under Z dephasing at (0, 3),
// where no product reads: in sector s site 1 sees the field (-2, -3s), perpendicular to its watching, and its turn
// follows the sector, the conditioned turn exp(-i·theta·X_0·Z_1), a frame in the sense of
// experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md (it commutes with every jump), read without its angle. The frames of
// the other sites are asked blind, 3^k of them for k sites that are not controls.
//
// Parent: the letter cube, whose letters, heights, arrows and one-site moves it reads with; the sextant's sibling,
// which asks the cube's moves on the whole generator, uniform on every site. Its own are the letters (the binomial
// equations), the reading and every N.
//
// Deliberately outside: jump strings in a Cell (EveryN reads one-site jumps only) and jumps on several sites that are
// not Pauli strings, the numbers (the Python twin takes the roots), site maps that are no such sandwich (the Python
// twin's cube search and machine), bits a sandwich depends on other than a conserved unwatched letter's and kinds that
// change with a control's bit (ReadSectors),
// frames other than one Clifford axis per site carried onto Z (ReadRotated, ReadSectors), relabellings and turned
// frames in EveryN (and with them weights along X or Y there), a relabelling and a turned frame together, and a silence's
// meaning: when the letters are silent, nothing of this form may exist or the element may not be such a sandwich, and
// the theodolite does not decide which.
//
// Words, fenced at the door: a "turn" here is a site factor's entry x, a turn about Z (a real angle) or a thermal weight
// (an imaginary one), not the letter cube's turn by X^N and not GammaFold's per-site turn gamma -> -gamma; a "kind" is
// diagonal or anti-diagonal; a "reading" is the theodolite's answer for one setting, not the sextant's Reading of a
// move; a "traverse" is its answer for every N; a "setting" is the system read, as in the sextant.
public sealed class Theodolite : GameObject
{
    public Theodolite(LetterCube cube) : base(cube) { }

    // left: what the theodolite itself produces.
    public override IReadOnlyList<string> Own => new[] { "letters", "reading", "every N" };

    public enum Relation { Pi, Reflection, Copy }

    // the branches asked: null both (plain first), or one of them
    static bool[] Branches(bool? transposed) => transposed is { } t ? new[] { t } : new[] { false, true };

    // the plain all-diagonal copies, the group that holds the identity (left out, see the head comment)
    static bool Gauge(Relation rel, bool transposed, IEnumerable<(Kind A, Kind B)> kinds)
        => rel == Relation.Copy && !transposed && kinds.All(k => k == (Kind.Diagonal, Kind.Diagonal));
    // The same group seen in a turned frame (ReadRotated): a site whose axis X (Y) is carried onto Z sees the plain
    // diagonal factors span{I, Z} as span{I, X} (span{I, Y}), whose monomial factors are the identity and the
    // anti-diagonal factor with x = 1 (x = -1); a site left on Z keeps any diagonal factor. A plain copy read there is
    // that group exactly when every solution of its system has those factors, decided by Binomials.Implies; on the
    // all-Z word this is Gauge, and the turned frame's own diagonal copies (turns about X or Y) are read, the group
    // in disguise is not.
    static bool PlainGaugeInFrame(Binomials.Reduced reduced, IReadOnlyList<(Kind A, Kind B)> kinds, string axes)
    {
        var pins = new List<Binomial>();
        for (int l = 0; l < kinds.Count; l++)
        {
            char a = axes[l];
            if (a == 'Z')
            {
                if (kinds[l] != (Kind.Diagonal, Kind.Diagonal)) return false;
                continue;
            }
            pins.Add(GroupPin(X(l), GroupTurn(a, kinds[l].A)));
            pins.Add(GroupPin(Y(l), GroupTurn(a, kinds[l].B)));
        }
        return pins.All(p => Binomials.Implies(reduced, p));
    }

    // the turn a factor of the plain group has on a site whose axis X or Y is carried onto Z: 1 for the identity and for
    // X's anti-diagonal factor, -1 for Y's
    static long GroupTurn(char axis, Kind k) => k == Kind.Diagonal || axis == 'X' ? 1 : -1;

    static Binomial GroupPin(string turn, long value)
        => new(new Dictionary<string, int> { [turn] = 1 }, GaussBig.Of(value), GaussBig.One, "the identity's group");

    static Binomial GroupRatio(string turn, string other)
        => new(new Dictionary<string, int> { [turn] = 1, [other] = -1 }, GaussBig.One, GaussBig.One, "the identity's group");

    public enum Kind { Diagonal, AntiDiagonal }
    public enum Shape { Uniform, Turned, Periodic, Stepped, Closed }

    static readonly (Kind, Kind)[] KindPairs =
    {
        (Kind.Diagonal, Kind.Diagonal), (Kind.Diagonal, Kind.AntiDiagonal),
        (Kind.AntiDiagonal, Kind.Diagonal), (Kind.AntiDiagonal, Kind.AntiDiagonal),
    };

    // A setting: n sites, H as Pauli strings with integer coefficients (a one-letter string is a field), one-site jumps
    // and jump strings with integer rates. Rational rates and couplings are scaled to integers first: every equation the theodolite reads
    // is homogeneous in one site's table or one support's terms, so a common factor changes none of them.
    public sealed class Setting
    {
        public int N { get; }
        public IReadOnlyList<(PauliString Term, long Coefficient)> H { get; }
        public IReadOnlyList<(int Site, Gauss[,] Jump, long Rate)> Jumps { get; }

        // Jumps that are Pauli strings on two or more sites at once, rho -> J·rho·J at its rate (a string with one letter
        // is moved to Jumps as that letter's matrix, a rate of zero drops the jump). A negative rate is formal, a
        // negative density, read like any other; between two settings it reads a mirror image with a reversed rate.
        public IReadOnlyList<(PauliString Jump, long Rate)> StringJumps { get; }

        // the largest support a jump string may have: its equations run over the 4^k cells of the support
        public const int MaxJumpSupport = 8;

        // The integer ceiling, in the sextant's measure: a setting's input sum W is the sum of |coefficient| over the
        // terms of H and of |rate|·|K|² over the jumps K, |K|² the sum of the squared moduli of a jump's entries, 2^k
        // for a jump string on k sites, summed in BigInteger; W may not pass MaxInputSum. A jump at rate zero, or with
        // a zero matrix, adds nothing to W and needs no bound of its own: what is computed from its entries alone or
        // from its rate alone, wrapped or not, is multiplied by the other, zero, before it enters a table, and in
        // unchecked long a wrapped value times zero is still zero. The sextant's own ceiling, 2^46, sits below this
        // one, so every setting the sextant hands over passes. Everything else computed from the inputs in unchecked
        // long stays below 2^6 times the W of the setting in the frame it is read in (between two settings, the larger
        // of the two). A site's table times two is at most four times the site's share of W: the field part -2i(h·rho -
        // rho·h') at most 2·2·Σ|c|, the jump part rate·(2·J·rho·J^dagger - J^dagger·J·rho - rho·J^dagger·J) at most
        // 4·|rate|·|K|², each entry of J⊗J̄ and of J^dagger·J at most |K|² by Cauchy-Schwarz. Its traceless part times
        // eight, four times it less its trace, is at most 32 times, and an entry of a site equation sums two of those,
        // the sandwich being one monomial per row and column: 64 times. A support's Hamiltonian sums coefficients times
        // units, at most W, and its equations compare entries; a jump support's dissipator sums rates times units, at
        // most W/4, and an entry of its equation sums two; a sector's constant sums coefficients, at most W, and
        // differences of two are compared. Rotated carries a setting into a frame where each coefficient and rate is up
        // to four times larger (a turned jump M·J·M^dagger, M = √2·U, has four times the |K|² at the same rate); it,
        // Relabelled and the sector settings are settings again, built against four times the ceiling. So a setting
        // inside the ceiling is read in every frame below 2^6·2^54 = 2^60, and a turned setting whose next turn would
        // pass four times the ceiling is refused where that turn is built, inside the reader. The solver (Binomials)
        // takes a constant of any size, in BigInteger or modulo a prime; its exponents come from the kinds and the sites,
        // not from the inputs. A cell holds its own ceiling (Cell.MaxInputSum); the stitch's arithmetic is not covered here.
        public const long MaxInputSum = 1L << 52;

        // the bound a setting carried from another one is built against: Rotated's factor four
        internal const long CarriedInputSum = 4 * MaxInputSum;

        // W, the input sum the ceiling bounds
        public BigInteger InputSum { get; }

        public Setting(int n, IEnumerable<(PauliString, long)> h, IEnumerable<(int, Gauss[,], long)> jumps)
            : this(n, h, jumps, Array.Empty<(PauliString, long)>()) { }

        public Setting(int n, IEnumerable<(PauliString, long)> h, IEnumerable<(int, Gauss[,], long)> jumps,
            IEnumerable<(PauliString, long)> stringJumps)
            : this(n, h, jumps, stringJumps, MaxInputSum) { }

        internal Setting(int n, IEnumerable<(PauliString, long)> h, IEnumerable<(int, Gauss[,], long)> jumps,
            IEnumerable<(PauliString, long)> stringJumps, long ceiling)
        {
            if (n < 1 || n > 12) throw new ArgumentOutOfRangeException(nameof(n), n, "1 to 12 sites");
            N = n;
            H = h.Where(t => !t.Item1.IsIdentity && t.Item2 != 0).ToList();
            var oneSite = jumps.ToList();
            var strings = new List<(PauliString, long)>();
            ulong inside = (1UL << n) - 1;
            foreach (var (term, _) in H)
                if (((term.X | term.Z) & ~inside) != 0) throw new ArgumentException($"a term of H reaches past site {n - 1}", nameof(h));
            foreach (var (j, rate) in stringJumps)
            {
                if (j.IsIdentity) throw new ArgumentException("a jump string is not the identity", nameof(stringJumps));
                if (((j.X | j.Z) & ~inside) != 0) throw new ArgumentException($"a jump string reaches past site {n - 1}", nameof(stringJumps));
                if (rate == 0) continue;
                var sup = Support(j);
                if (sup.Length == 1) { oneSite.Add((sup[0], LetterMatrix(j.Letter(sup[0])), rate)); continue; }
                if (sup.Length > MaxJumpSupport)
                    throw new ArgumentException($"a jump string acts on at most {MaxJumpSupport} sites", nameof(stringJumps));
                strings.Add((j, rate));
            }
            Jumps = oneSite;
            StringJumps = strings;
            foreach (var (site, _, _) in Jumps)
                if (site < 0 || site >= n) throw new ArgumentOutOfRangeException(nameof(jumps), site, $"sites run from 0 to {n - 1}");
            var sum = BigInteger.Zero;
            foreach (var (_, c) in H) sum += BigInteger.Abs(c);
            foreach (var (_, jump, rate) in Jumps)
                sum += BigInteger.Abs(rate) * SquaredNorm(jump);
            foreach (var (j, rate) in StringJumps)
                sum += BigInteger.Abs(rate) * (BigInteger.One << Support(j).Length);
            InputSum = sum;
            if (sum > ceiling)
                throw new ArgumentOutOfRangeException(null, sum,
                    $"the sum of |coefficient| over the terms of H and of |rate|·|K|² over the jumps K passes {ceiling}");
        }

        // |K|², the sum of the squared moduli of a matrix's entries, in BigInteger
        internal static BigInteger SquaredNorm(Gauss[,] k)
        {
            var s = BigInteger.Zero;
            foreach (var e in k) s += (BigInteger)e.Re * e.Re + (BigInteger)e.Im * e.Im;
            return s;
        }

        // H from strings, site 0 first ("XIY" puts X on site 0 and Y on site 2)
        public static Setting Of(int n, IEnumerable<(string Letters, long Coefficient)> h, IEnumerable<(int, Gauss[,], long)> jumps)
            => new(n, h.Select(t => (PauliString.Parse(t.Letters.PadRight(n, 'I')), t.Coefficient)), jumps);

        // with jump strings, written the same way ("ZX" on two sites, "ZIZ" on sites 0 and 2)
        public static Setting Of(int n, IEnumerable<(string Letters, long Coefficient)> h, IEnumerable<(int, Gauss[,], long)> jumps,
            IEnumerable<(string Letters, long Rate)> stringJumps)
            => new(n, h.Select(t => (PauliString.Parse(t.Letters.PadRight(n, 'I')), t.Coefficient)), jumps,
                stringJumps.Select(j => (PauliString.Parse(j.Letters.PadRight(n, 'I')), j.Rate)));

        internal int[] Support(PauliString t) => Enumerable.Range(0, N).Where(l => t.Letter(l) != 'I').ToArray();

        // the supports of the jump strings, each once, in a fixed order
        internal List<int[]> JumpSupports() => StringJumps.Select(j => Support(j.Jump))
            .GroupBy(sup => string.Join(",", sup)).Select(g => g.First()).OrderBy(sup => string.Join(",", sup), StringComparer.Ordinal)
            .ToList();

        // The same system seen in a turned frame, times four: site l's axis axes[l] carried onto Z by U_l, so the
        // generator is 4·Ad_U·L·Ad_U^-1. U_X = (X + Z)/√2 (X <-> Z, Y -> -Y), U_Y = (1 - iX)/√2 (Y -> Z, Z -> -Y),
        // U_Z = 1. A jump J on a turned site becomes M·J·M^dagger, M = √2·U integral, so its rate stays; every other
        // rate and every coefficient of H takes the factor four.
        public Setting Rotated(string axes)
        {
            if (axes.Length != N || axes.Any(a => a is not ('X' or 'Y' or 'Z')))
                throw new ArgumentException("one axis X, Y or Z per site", nameof(axes));
            var h = H.Select(t =>
            {
                var letters = new char[N];
                long sign = 1;
                for (int l = 0; l < N; l++)
                {
                    var (letter, sg) = Turn(axes[l], t.Term.Letter(l));
                    letters[l] = letter;
                    sign *= sg;
                }
                return (PauliString.Parse(new string(letters)), 4 * sign * t.Coefficient);
            });
            var jumps = Jumps.Select(j => axes[j.Site] == 'Z'
                ? (j.Site, j.Jump, 4 * j.Rate)
                : (j.Site, Sandwich(TurnMatrix(axes[j.Site]), j.Jump), j.Rate));
            // a jump string's letters turn into letters up to a sign, which rho -> J·rho·J does not see; its rate
            // takes the factor four like every term
            var strings = StringJumps.Select(j =>
            {
                var letters = new char[N];
                for (int l = 0; l < N; l++) letters[l] = Turn(axes[l], j.Jump.Letter(l)).Item1;
                return (PauliString.Parse(new string(letters)), 4 * j.Rate);
            });
            return new Setting(N, h, jumps, strings, CarriedInputSum);
        }

        // the letter P becomes sign·P' under U·P·U^dagger
        static (char, long) Turn(char axis, char p) => (axis, p) switch
        {
            ('X', 'X') => ('Z', 1), ('X', 'Z') => ('X', 1), ('X', 'Y') => ('Y', -1),
            ('Y', 'Y') => ('Z', 1), ('Y', 'Z') => ('Y', -1), ('Y', 'X') => ('X', 1),
            _ => (p, 1),
        };

        static Gauss[,] TurnMatrix(char axis) => axis == 'X'
            ? new[,] { { Gauss.One, Gauss.One }, { Gauss.One, -Gauss.One } }                    // X + Z
            : new[,] { { Gauss.One, new Gauss(0, -1) }, { new Gauss(0, -1), Gauss.One } };     // 1 - iX

        static Gauss[,] Sandwich(Gauss[,] m, Gauss[,] j)
        {
            var o = new Gauss[2, 2];
            for (int a = 0; a < 2; a++)
                for (int b = 0; b < 2; b++)
                {
                    var v = Gauss.Zero;
                    for (int k = 0; k < 2; k++)
                        for (int q = 0; q < 2; q++)
                            v = v + m[a, k] * j[k, q] * m[b, q].Conj;                            // M·J·M^dagger
                    o[a, b] = v;
                }
            return o;
        }

        // the same system with site l carried to site pi[l]: P_pi·L·P_pi^-1 is this setting's generator
        public Setting Relabelled(IReadOnlyList<int> pi)
        {
            if (pi.Count != N || pi.Distinct().Count() != N || pi.Any(v => v < 0 || v >= N))
                throw new ArgumentException("a relabelling is a permutation of the sites", nameof(pi));
            PauliString Moved(PauliString t)
            {
                var letters = new char[N];
                for (int l = 0; l < N; l++) letters[pi[l]] = t.Letter(l);
                return PauliString.Parse(new string(letters));
            }
            return new Setting(N, H.Select(t => (Moved(t.Term), t.Coefficient)), Jumps.Select(j => (pi[j.Site], j.Jump, j.Rate)),
                StringJumps.Select(j => (Moved(j.Jump), j.Rate)), CarriedInputSum);
        }
    }

    // One site of a chain repeated: its jumps, its fields (letter, coefficient) and its windows (letters, offsets from
    // the window's first site, coefficient), e.g. ("XZX", {0, 1, 2}, 3).
    public sealed class Cell
    {
        public IReadOnlyList<(Gauss[,] Jump, long Rate)> Jumps { get; }
        public IReadOnlyList<(char Letter, long Coefficient)> Fields { get; }
        public IReadOnlyList<(string Letters, int[] Offsets, long Coefficient)> Windows { get; }

        // The cell's own ceiling, in the setting's measure with every rate counted at least once, since EveryN with
        // rateFree reads each channel at rate 1: the sum of |coefficient| over the fields and the windows and of
        // max(|rate|, 1)·|K|² over the jumps may not pass it. EveryN computes the site tables of the cell itself, below
        // 2^6 times that sum, and every chain or ring built from the cell (Chain, Ring, at most the twelve sites a
        // setting holds) holds each field, window and jump at most once per site, so its W is at most twelve times the
        // cell's, below the setting's ceiling.
        public const long MaxInputSum = 1L << 48;

        public Cell(IEnumerable<(Gauss[,], long)> jumps, IEnumerable<(char, long)>? fields = null,
            IEnumerable<(string, int[], long)>? windows = null)
        {
            Jumps = jumps.ToList();
            Fields = (fields ?? Enumerable.Empty<(char, long)>()).ToList();
            Windows = (windows ?? Enumerable.Empty<(string, int[], long)>()).ToList();
            var sum = BigInteger.Zero;
            foreach (var (_, c) in Fields) sum += BigInteger.Abs(c);
            foreach (var (_, _, c) in Windows) sum += BigInteger.Abs(c);
            foreach (var (jump, rate) in Jumps) sum += BigInteger.Max(BigInteger.Abs(rate), BigInteger.One) * Setting.SquaredNorm(jump);
            if (sum > MaxInputSum)
                throw new ArgumentOutOfRangeException(null, sum,
                    $"the sum of |coefficient| over the fields and windows and of max(|rate|, 1)·|K|² over the jumps passes {MaxInputSum}");
        }

        // identity letters dropped, offsets shifted to start at 0, one-letter windows moved to the fields
        public Cell Normalized()
        {
            var fields = new List<(char, long)>(Fields);
            var windows = new List<(string, int[], long)>();
            foreach (var (letters, off, c) in Windows)
            {
                var kept = letters.Select((ch, i) => (ch, o: off[i])).Where(t => t.ch != 'I').ToList();
                if (kept.Count == 0) continue;
                if (kept.Count == 1) { fields.Add((kept[0].ch, c)); continue; }
                int m = kept.Min(t => t.o);
                windows.Add((new string(kept.Select(t => t.ch).ToArray()), kept.Select(t => t.o - m).ToArray(), c));
            }
            return new Cell(Jumps, fields, windows);
        }

        public int Span => Windows.Count == 0 ? 1 : Windows.Max(w => w.Offsets.Max()) + 1;

        public Setting Chain(int length)
        {
            var h = new List<(PauliString, long)>();
            for (int l = 0; l < length; l++)
                foreach (var (letter, c) in Fields)
                    h.Add((OnSites(length, new[] { l }, new[] { letter }), c));
            foreach (var (letters, off, c) in Windows)
                for (int start = 0; start + off.Max() < length; start++)
                    h.Add((OnSites(length, off.Select(o => start + o).ToArray(), letters.ToCharArray()), c));
            var jumps = Enumerable.Range(0, length).SelectMany(l => Jumps.Select(j => (l, j.Jump, j.Rate)));
            return new Setting(length, h, jumps);
        }

        // the smallest ring the cell closes into: every window on sites of its own, and at least three sites
        public int SmallestRing => Math.Max(3, Span);

        // the cell on every site of a ring of n sites, every window at every start, its sites taken modulo n
        public Setting Ring(int n)
        {
            if (n < SmallestRing) throw new ArgumentOutOfRangeException(nameof(n), n, $"a ring of this cell has at least {SmallestRing} sites");
            var h = new List<(PauliString, long)>();
            for (int l = 0; l < n; l++)
                foreach (var (letter, c) in Fields)
                    h.Add((OnSites(n, new[] { l }, new[] { letter }), c));
            foreach (var (letters, off, c) in Windows)
                for (int start = 0; start < n; start++)
                    h.Add((OnSites(n, off.Select(o => (start + o) % n).ToArray(), letters.ToCharArray()), c));
            var jumps = Enumerable.Range(0, n).SelectMany(l => Jumps.Select(j => (l, j.Jump, j.Rate)));
            return new Setting(n, h, jumps);
        }

        static PauliString OnSites(int n, int[] sites, char[] letters)
        {
            var s = Enumerable.Repeat('I', n).ToArray();
            for (int i = 0; i < sites.Length; i++) s[sites[i]] = letters[i];
            return PauliString.Parse(new string(s));
        }
    }

    // ---------------------------------------------------------------- the letters: one site, one support

    sealed class SilentException : Exception
    {
        public SilentException(string where) : base(where) { }
    }

    static Gauss[,] Id2 => LetterMatrix('I');

    static Gauss[,] Mul2(Gauss[,] a, Gauss[,] b)
    {
        var c = new Gauss[2, 2];
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
                c[i, j] = a[i, 0] * b[0, j] + a[i, 1] * b[1, j];
        return c;
    }

    static Gauss[,] Dagger(Gauss[,] a)
    {
        int d = a.GetLength(0);
        var t = new Gauss[d, d];
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
                t[i, j] = a[j, i].Conj;
        return t;
    }

    static Gauss[,] Transpose(Gauss[,] a)
    {
        int d = a.GetLength(0);
        var t = new Gauss[d, d];
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
                t[i, j] = a[j, i];
        return t;
    }

    // rho -> a·rho·b on one site, in cells (|0><0|, |0><1|, |1><0|, |1><1|, row-major): kron(a, b^T)
    static Gauss[,] Lr(Gauss[,] a, Gauss[,] b)
    {
        var m = new Gauss[4, 4];
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
                for (int k = 0; k < 2; k++)
                    for (int l = 0; l < 2; l++)
                        m[2 * i + j, 2 * k + l] = a[i, k] * b[l, j];
        return m;
    }

    // one site's generator times two (integral): the field -i[h, .] and every jump rate·D[J]; with braFields the bra
    // carries its own field, -i(h·rho - rho·h')
    static Gauss[,] SiteTimesTwo(IEnumerable<(char Letter, long Coefficient)> fields, IEnumerable<(Gauss[,] Jump, long Rate)> jumps,
        IEnumerable<(char Letter, long Coefficient)>? braFields = null)
    {
        var t = new Gauss[4, 4];
        Gauss[,] Field(IEnumerable<(char Letter, long Coefficient)> fs)
        {
            var h = new Gauss[2, 2];
            foreach (var (letter, c) in fs)
            {
                var p = LetterMatrix(letter);
                for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) h[i, j] = h[i, j] + c * p[i, j];
            }
            return h;
        }
        var hl = Lr(Field(fields), Id2);
        var hr = Lr(Id2, Field(braFields ?? fields));
        var minusTwoI = new Gauss(0, -2);
        for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++) t[r, c] = t[r, c] + minusTwoI * (hl[r, c] - hr[r, c]);
        foreach (var (jump, rate) in jumps)
        {
            var jd = Dagger(jump);
            var jdj = Mul2(jd, jump);
            var sandwich = Lr(jump, jd);
            var left = Lr(jdj, Id2);
            var right = Lr(Id2, jdj);
            for (int r = 0; r < 4; r++)
                for (int c = 0; c < 4; c++)
                    t[r, c] = t[r, c] + rate * (2 * sandwich[r, c] - left[r, c] - right[r, c]);
        }
        return t;
    }

    // the traceless part times eight: 8·(L - tr L/4) = 4·(2L) - tr(2L)·1, integral
    static Gauss[,] TracelessTimesEight(Gauss[,] twice)
    {
        var tr = twice[0, 0] + twice[1, 1] + twice[2, 2] + twice[3, 3];
        var m = new Gauss[4, 4];
        for (int r = 0; r < 4; r++)
            for (int c = 0; c < 4; c++)
                m[r, c] = 4 * twice[r, c] - (r == c ? tr : Gauss.Zero);
        return m;
    }

    static Gauss[,] Target(Gauss[,] m, Relation rel)
    {
        if (rel == Relation.Copy) return m;
        var t = rel == Relation.Pi ? m : Dagger(m);
        int d = t.GetLength(0);
        var o = new Gauss[d, d];
        for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) o[i, j] = -t[i, j];
        return o;
    }

    // a factor's nonzero entries (row, column, exponent of its turn): diag(1, x) or [[0, x], [1, 0]]
    static (int Row, int Col, int Exp)[] FactorEntries(Kind k) => k == Kind.Diagonal
        ? new[] { (0, 0, 0), (1, 1, 1) }
        : new[] { (0, 1, 1), (1, 0, 0) };

    // rho -> A·rho^(T)·B on one site, in cells: per entry whether it is nonzero and its exponents of (x, y)
    static (bool On, int Ex, int Ey)[,] SiteMap(Kind ka, Kind kb, bool transposed)
    {
        var e = new (bool, int, int)[4, 4];
        foreach (var (i, k, ex) in FactorEntries(ka))
            foreach (var (l, j, ey) in FactorEntries(kb))
                e[2 * i + j, 2 * k + l] = (true, ex, ey);
        if (!transposed) return e;
        int[] perm = { 0, 2, 1, 3 };
        var t = new (bool, int, int)[4, 4];
        for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++) t[r, c] = e[r, perm[c]];
        return t;
    }

    // The site equation E·L° = T(L°)·E for every piece, as binomials in (x, y); null when an entry is a single
    // monomial (no nonzero solution); throws past two monomials (silent).
    static List<Binomial>? SiteEquations(IReadOnlyList<(Gauss[,] From, Gauss[,] To)> pieces, Relation rel, Kind ka, Kind kb,
        bool transposed, string x, string y, string origin)
    {
        var e = SiteMap(ka, kb, transposed);
        var outs = new List<Binomial>();
        foreach (var (l8, to) in pieces)
        {
            var tg = Target(to, rel);
            for (int r = 0; r < 4; r++)
                for (int c = 0; c < 4; c++)
                {
                    var terms = new Dictionary<(int, int), Gauss>();
                    for (int k = 0; k < 4; k++)
                    {
                        if (e[r, k].On && !l8[k, c].IsZero) AddTerm(terms, (e[r, k].Ex, e[r, k].Ey), l8[k, c]);
                        if (e[k, c].On && !tg[r, k].IsZero) AddTerm(terms, (e[k, c].Ex, e[k, c].Ey), -tg[r, k]);
                    }
                    var nz = terms.Where(kv => !kv.Value.IsZero).ToList();
                    if (nz.Count == 0) continue;
                    if (nz.Count == 1) return null;
                    if (nz.Count > 2) throw new SilentException($"{origin}: {nz.Count} monomials");
                    var ((ex1, ey1), c1) = (nz[0].Key, nz[0].Value);
                    var ((ex2, ey2), c2) = (nz[1].Key, nz[1].Value);
                    var exps = new Dictionary<string, int>();
                    if (ex1 != ex2) exps[x] = ex1 - ex2;
                    if (ey1 != ey2) exps[y] = ey1 - ey2;
                    outs.Add(new Binomial(exps, GaussBig.Of(-c2), GaussBig.Of(c1), origin));
                }
        }
        return outs;
    }

    static void AddTerm(Dictionary<(int, int), Gauss> terms, (int, int) m, Gauss v)
        => terms[m] = terms.TryGetValue(m, out var old) ? old + v : v;

    // the Hamiltonian of the terms whose support is exactly these sites, on them in this order (first site the most
    // significant bit)
    static Gauss[,] HamiltonianOn(Setting s, int[] support)
    {
        int k = support.Length, d = 1 << k;
        var h = new Gauss[d, d];
        foreach (var (term, c) in s.H)
        {
            if (!s.Support(term).SequenceEqual(support)) continue;
            var m = new Gauss[1, 1] { { Gauss.One } };
            foreach (int site in support) m = Kron(m, LetterMatrix(term.Letter(site)));
            for (int i = 0; i < d; i++) for (int j = 0; j < d; j++) h[i, j] = h[i, j] + c * m[i, j];
        }
        return h;
    }

    static Gauss[,] Kron(Gauss[,] a, Gauss[,] b)
    {
        int ra = a.GetLength(0), rb = b.GetLength(0);
        var m = new Gauss[ra * rb, ra * rb];
        for (int i = 0; i < ra; i++)
            for (int j = 0; j < ra; j++)
                for (int k = 0; k < rb; k++)
                    for (int l = 0; l < rb; l++)
                        m[i * rb + k, j * rb + l] = a[i, j] * b[k, l];
        return m;
    }

    // The support equation, left (A_S·h'^(T)·A_S^-1 = s·h) or right (B_S^-1·h'^(T)·B_S = s·h), as binomials in the
    // support's turns, h' the source's terms and h the target's (the same setting unless the sites are relabelled).
    // A monomial factor sends basis state i to pi(i) with the monomial m_i, so every entry of the
    // conjugated h is one monomial times one entry of h: (A h A^-1)_ij = m_i h_pi(i)pi(j) / m_j and
    // (B^-1 h B)_ij = h_pi(i)pi(j) m_pi(j) / m_pi(i). Null when an entry has no nonzero solution.
    static List<Binomial>? SupportEquations(Gauss[,] hFrom, Gauss[,] h, Relation rel, bool transposed, IReadOnlyList<Kind> kinds,
        IReadOnlyList<string> turns, bool left, string origin)
    {
        int k = kinds.Count;
        return SupportRows(hFrom, h, rel, transposed, Flips(kinds), left)?.Select(row =>
        {
            var exps = new Dictionary<string, int>();
            for (int p = 0; p < k; p++)
                if (Exponent(row.Top, row.Bottom, k, p) is var e && e != 0) exps[turns[p]] = e;
            return new Binomial(exps, row.Num, row.Den, origin);
        }).ToList();
    }

    // the anti-diagonal kinds as a word, the first site the most significant bit
    static int Flips(IReadOnlyList<Kind> kinds) => kinds.Aggregate(0, (w, k) => 2 * w + (k == Kind.AntiDiagonal ? 1 : 0));

    // the exponent of the p-th of k turns in a row that reads one basis state's monomial over another's
    static int Exponent(int top, int bottom, int k, int p) => ((top >> (k - 1 - p)) & 1) - ((bottom >> (k - 1 - p)) & 1);

    // The support equation without names, on the bits of the basis states. With the anti-diagonal sites as the word
    // `flips`, pi(i) = i ^ flips, and pi(i) is also the exponents of m_i, one bit per turn: diag(1, x) carries its turn
    // where the bit of i is 1, [[0, x], [1, 0]] where it is 0. So a row's exponents are the bits of Top less those of Bottom.
    static List<(int Top, int Bottom, GaussBig Num, GaussBig Den)>? SupportRows(Gauss[,] hFrom, Gauss[,] h, Relation rel, bool transposed,
        int flips, bool left)
    {
        int d = h.GetLength(0);
        int sign = (rel == Relation.Pi && !transposed) || (rel != Relation.Pi && transposed) ? -1 : 1;
        var ht = transposed ? Transpose(hFrom) : hFrom;
        var outs = new List<(int, int, GaussBig, GaussBig)>();
        for (int i = 0; i < d; i++)
            for (int j = 0; j < d; j++)
            {
                var conj = ht[i ^ flips, j ^ flips];
                var rhs = sign * h[i, j];
                if (conj.IsZero && rhs.IsZero) continue;
                if (conj.IsZero || rhs.IsZero) return null;
                if (i == j)                                                     // no turn left: the entries must agree
                {
                    if (conj == rhs) continue;
                    return null;
                }
                var (top, bottom) = left ? (i ^ flips, j ^ flips) : (j, i);
                outs.Add((top, bottom, GaussBig.Of(rhs), GaussBig.Of(conj)));
            }
        return outs;
    }

    // The jump-support equation E_S·D_S(from) = T(D_S(to))·E_S, D_S = sum of rate·(rho -> J·rho·J) over the jump strings
    // whose support is exactly these sites. A jump string's dissipator is rate·(J·rho·J - rho): the part -rate·rho is
    // the identity and goes into the constant, and rho -> J·rho·J has no part that is the identity on any one site of
    // the support (each site's rho -> P·rho·P is traceless on its four cells), so it mixes neither with the site tables
    // nor with the constant. It is two-sided on every site of the support, where the terms of H are one-sided (left or
    // right multiplications), and a monomial sandwich keeps that apart, so the support's left and right equations of H
    // stand as they are and these come beside them. E_S is monomial on the 4^k cells and every rho -> J·rho·J a signed
    // permutation, so every entry of E·D - T(D)·E holds at most two monomials: binomial or unsolvable, never silent, and
    // its unknowns are the left and the right turns together. Both sides are walked cell by cell, not as 4^k-square
    // matrices. Null when an entry has no nonzero solution.
    static List<Binomial>? JumpSupportEquations(IReadOnlyList<(PauliString Jump, long Rate)> jFrom, IReadOnlyList<(PauliString Jump, long Rate)> jTo,
        int[] support, Relation rel, bool transposed, IReadOnlyList<(Kind A, Kind B)> kinds, IReadOnlyList<string> xs,
        IReadOnlyList<string> ys, string origin)
    {
        int k = support.Length, cells = 1 << (2 * k);
        int Digit(int cell, int p) => (cell >> (2 * (k - 1 - p))) & 3;

        // rho -> P·rho·P on one site, by column: the one row it reaches and the entry there
        var columns = new Dictionary<char, (int Row, Gauss V)[]>();
        foreach (char letter in "XYZ")
        {
            var lr = Lr(LetterMatrix(letter), LetterMatrix(letter));
            var col = new (int, Gauss)[4];
            for (int c = 0; c < 4; c++)
                for (int r = 0; r < 4; r++)
                    if (!lr[r, c].IsZero) col[c] = (r, lr[r, c]);
            columns[letter] = col;
        }
        Dictionary<(int Row, int Col), Gauss> Dissipator(IReadOnlyList<(PauliString Jump, long Rate)> jumps)
        {
            var d = new Dictionary<(int, int), Gauss>();
            foreach (var (j, rate) in jumps)
            {
                var letters = support.Select(j.Letter).ToArray();
                for (int c = 0; c < cells; c++)
                {
                    int row = 0;
                    var v = Gauss.One;
                    for (int p = 0; p < k; p++)
                    {
                        var (rd, e) = columns[letters[p]][Digit(c, p)];
                        row = row * 4 + rd;
                        v = v * e;
                    }
                    var key = (row, c);
                    d[key] = (d.TryGetValue(key, out var old) ? old : Gauss.Zero) + rate * v;
                }
            }
            return d;
        }
        var dFrom = Dissipator(jFrom);
        var dTo = Dissipator(jTo);
        // T(D): -D for the Pi-reflection, -D^dagger for the reflection, D for a copy
        var target = new Dictionary<(int, int), Gauss>();
        foreach (var ((r, c), v) in dTo)
        {
            if (v.IsZero) continue;
            if (rel == Relation.Copy) target[(r, c)] = v;
            else if (rel == Relation.Pi) target[(r, c)] = -v;
            else target[(c, r)] = -v.Conj;
        }

        // E_S site by site: each row reaches one column, with the exponents of that site's (x, y)
        var maps = new (int Col, int Ex, int Ey)[k][];
        var rowOf = new int[k][];
        for (int p = 0; p < k; p++)
        {
            var e = SiteMap(kinds[p].A, kinds[p].B, transposed);
            maps[p] = new (int, int, int)[4];
            rowOf[p] = new int[4];
            for (int r = 0; r < 4; r++)
                for (int c = 0; c < 4; c++)
                    if (e[r, c].On) { maps[p][r] = (c, e[r, c].Ex, e[r, c].Ey); rowOf[p][c] = r; }
        }
        (int Col, int[] Exps) Forward(int row)
        {
            int col = 0;
            var ex = new int[2 * k];
            for (int p = 0; p < k; p++)
            {
                var (c, a, b) = maps[p][Digit(row, p)];
                col = col * 4 + c;
                ex[2 * p] = a;
                ex[2 * p + 1] = b;
            }
            return (col, ex);
        }
        int Back(int col)
        {
            int row = 0;
            for (int p = 0; p < k; p++) row = row * 4 + rowOf[p][Digit(col, p)];
            return row;
        }

        // every entry of E·D(from) - T(D(to))·E as monomials in the turns
        var entries = new Dictionary<(int, int), Dictionary<string, (int[] Exps, Gauss C)>>();
        void Add(int r, int c, int[] exps, Gauss v)
        {
            if (!entries.TryGetValue((r, c), out var terms)) entries[(r, c)] = terms = new Dictionary<string, (int[], Gauss)>();
            string key = string.Join(",", exps);
            terms[key] = terms.TryGetValue(key, out var old) ? (exps, old.C + v) : (exps, v);
        }
        foreach (var ((kk, c), v) in dFrom)
        {
            if (v.IsZero) continue;
            int r = Back(kk);
            Add(r, c, Forward(r).Exps, v);                                        // (E·D)[r, c] = E[r, kk]·D[kk, c]
        }
        foreach (var ((r, kk), t) in target)
        {
            var (c, exps) = Forward(kk);
            Add(r, c, exps, -t);                                                  // (T(D)·E)[r, c] = T(D)[r, kk]·E[kk, c]
        }

        var outs = new List<Binomial>();
        foreach (var terms in entries.Values)
        {
            var nz = terms.Values.Where(t => !t.C.IsZero).ToList();
            if (nz.Count == 0) continue;
            if (nz.Count == 1) return null;
            if (nz.Count > 2) throw new InvalidOperationException($"{origin}: {nz.Count} monomials in one entry of a monomial map");
            var exps = new Dictionary<string, int>();
            for (int p = 0; p < k; p++)
            {
                int dx = nz[0].Exps[2 * p] - nz[1].Exps[2 * p], dy = nz[0].Exps[2 * p + 1] - nz[1].Exps[2 * p + 1];
                if (dx != 0) exps[xs[p]] = dx;
                if (dy != 0) exps[ys[p]] = dy;
            }
            outs.Add(new Binomial(exps, GaussBig.Of(-nz[1].C), GaussBig.Of(nz[0].C), origin));
        }
        return outs;
    }

    static IReadOnlyList<Gauss[,]> SitePieces(Setting s, int l, bool rateFree)
    {
        var fields = s.H.Where(t => s.Support(t.Term).SequenceEqual(new[] { l }))
            .Select(t => (t.Term.Letter(l), t.Coefficient)).ToList();
        var jumps = s.Jumps.Where(j => j.Site == l).Select(j => (j.Jump, j.Rate)).ToList();
        return Pieces(fields, jumps, rateFree);
    }

    // the whole site table, or with rateFree every channel at rate 1 and the fields apart (the element must hold at
    // every rate of every channel)
    static IReadOnlyList<Gauss[,]> Pieces(IReadOnlyList<(char, long)> fields, IReadOnlyList<(Gauss[,] Jump, long Rate)> jumps, bool rateFree)
    {
        if (!rateFree) return new[] { TracelessTimesEight(SiteTimesTwo(fields, jumps)) };
        var pieces = jumps.Select(j => TracelessTimesEight(SiteTimesTwo(Array.Empty<(char, long)>(), new[] { (j.Jump, 1L) }))).ToList();
        if (fields.Count > 0) pieces.Add(TracelessTimesEight(SiteTimesTwo(fields, Array.Empty<(Gauss[,], long)>())));
        return pieces;
    }

    static List<int[]> Supports(Setting s)
        => s.H.Select(t => s.Support(t.Term)).Where(sup => sup.Length >= 2)
            .GroupBy(sup => string.Join(",", sup)).Select(g => g.First()).OrderBy(sup => string.Join(",", sup), StringComparer.Ordinal)
            .ToList();

    // the jump strings whose support is exactly these sites
    static List<(PauliString Jump, long Rate)> JumpsOn(Setting s, int[] support)
        => s.StringJumps.Where(j => s.Support(j.Jump).SequenceEqual(support)).ToList();

    // ---------------------------------------------------------------- reading a setting

    // Relabelling: null for the site-local sandwich; otherwise pi, site l carried to site pi[l] before the sandwich.
    public sealed record Reading(bool Transposed, IReadOnlyList<(Kind A, Kind B)> Kinds, Binomials.Reduced System,
        IReadOnlyList<Binomial> Equations, IReadOnlyList<int>? Relabelling = null, string? Axes = null,
        IReadOnlyList<int>? Controls = null)
    {
        public IEnumerable<string> Lines()
        {
            yield return $"rho -> {(Transposed ? "A·rho^T·B" : "A·rho·B")} with " +
                         (Controls is { } cs ? $"A = sum over the bits sigma of the controls [{string.Join(", ", cs)}] of their kept or flipped bits ⊗ A_sigma, B likewise" : "A = ⊗A_l, B = ⊗B_l") +
                         (Relabelling is { } p ? $", after the sites are relabelled l -> [{string.Join(", ", p)}]" : "") +
                         (Axes is { } a ? $", in the frame where site l's axis {a} (letter l of the word) is Z" : "");
            for (int l = 0; l < Kinds.Count; l++)
                yield return Controls is { } c && c.Contains(l)
                    ? $"site {l}: a control, its bit {(Kinds[l].A == Kind.Diagonal ? "kept" : "flipped")} by A, {(Kinds[l].B == Kind.Diagonal ? "kept" : "flipped")} by B"
                    : Controls is not null
                        ? $"site {l}: A_{l} {Name(Kinds[l].A, $"x{l}.sigma")}, B_{l} {Name(Kinds[l].B, $"y{l}.tau")}"
                        : $"site {l}: A_{l} {Name(Kinds[l].A, $"x{l}")}, B_{l} {Name(Kinds[l].B, $"y{l}")}";
            foreach (var line in System.Lines()) yield return $"  {line}";
        }
    }

    static string Name(Kind k, string turn) => k == Kind.Diagonal ? $"diag(1, {turn})" : $"[[0, {turn}], [1, 0]]";

    static string X(int l) => $"x{l}";
    static string Y(int l) => $"y{l}";

    // A monomial sandwich carrying L onto T(L) - c, read from the letters, or null when the letters are silent.
    // branch: null asks the plain branch and then the transposed one, false or true only that one.
    public static Reading? Read(Setting s, Relation rel, bool? branch = null) => Between(s, s, null, rel, branch, same: true);

    // A sandwich in a turned frame: per site one axis (X, Y or Z) is carried onto Z by a one-site Clifford U_l (the
    // cube's h_zx for X, the quarter turn about X for Y, nothing for Z), and the letters are read there: the sandwich
    // E is read on the setting carried into the frame, whose generator is Ad_U·L·Ad_U^-1 (times Rotated's common
    // factor four) with Ad_U = ⊗U_l·(.)·U_l^dagger, a similarity, so the element of L itself is Ad_U^-1·E·Ad_U. X dephasing read on its own
    // axis becomes Z dephasing and a field in the YZ plane a field in the XY plane, the theodolite's own ground; a
    // thermal weight along X or Y, a full 2x2 matrix in the plain frame, becomes a diagonal factor there. Axes is the
    // word of the axes, site 0 first; the all-Z word is Read itself and is not asked. A site's axis is asked only where
    // that site's table can be carried onto itself in that frame, and the first word that reads is returned; null when
    // none does. A site with no field and no jump fits every axis, so a silence costs 3^k readings for k such sites.
    public static Reading? ReadRotated(Setting s, Relation rel, bool? branch = null)
    {
        int n = s.N;
        var fit = new List<char>[n];
        for (int l = 0; l < n; l++) fit[l] = new List<char>();
        foreach (char a in "ZXY")
        {
            var turned = s.Rotated(new string(a, n));
            for (int l = 0; l < n; l++)
            {
                var pieces = SitePieces(turned, l, rateFree: false);
                if (SiteFits(pieces, pieces, rel, branch)) fit[l].Add(a);
            }
        }
        IEnumerable<string> Words(int l)
        {
            if (l == n) { yield return ""; yield break; }
            foreach (char a in fit[l])
                foreach (var rest in Words(l + 1)) yield return a + rest;
        }
        foreach (var word in Words(0))
        {
            if (word.All(a => a == 'Z')) continue;
            var turned = s.Rotated(word);
            if (Between(turned, turned, null, rel, branch, same: true, axes: word) is { } r) return r with { Axes = word };
        }
        return null;
    }

    // A sandwich conditioned on the bits of the controls (the head comment's Sectors), asked in the plain frame of the
    // other sites first and then in every turned one; null when the setting has no control or nothing reads.
    public static Reading? ReadSectors(Setting s, Relation rel, bool? branch = null)
    {
        int n = s.N;
        var controls = new List<int>();
        var letter = new char[n];
        for (int u = 0; u < n; u++)
        {
            if (s.Jumps.Any(j => j.Site == u && j.Rate != 0)) continue;
            if (s.StringJumps.Any(j => j.Jump.Letter(u) != 'I')) continue;          // a jump string watches it
            var used = s.H.Select(t => t.Term.Letter(u)).Where(c => c != 'I').Distinct().ToList();
            if (used.Count != 1) continue;
            controls.Add(u);
            letter[u] = used[0];
        }
        if (controls.Count == 0 || controls.Count == n) return null;
        var rest = Enumerable.Range(0, n).Where(l => !controls.Contains(l)).ToArray();
        for (int code = 0; code < (int)Math.Pow(3, rest.Length); code++)
        {
            var word = new char[n];
            foreach (int u in controls) word[u] = letter[u];
            for (int i = 0, c = code; i < rest.Length; i++, c /= 3) word[rest[i]] = "ZXY"[c % 3];
            var w = new string(word);
            bool plain = w.All(a => a == 'Z');
            if (SectorRead(plain ? s : s.Rotated(w), controls, rest, rel, branch, w) is { } r) return plain ? r : r with { Axes = w };
        }
        return null;
    }

    // axes: the frame t was turned into, a letter per site (the controls' letters among them), all Z for the plain one
    static Reading? SectorRead(Setting t, List<int> controls, int[] rest, Relation rel, bool? branch, string axes)
    {
        int n = t.N, k = controls.Count, m = rest.Length, nb = 1 << k;
        // the sector settings on the other sites, and their constants
        var sectors = new Setting[nb];
        var constant = new long[nb];
        for (int sg = 0; sg < nb; sg++)
        {
            var terms = new Dictionary<string, long>();
            foreach (var (term, c) in t.H)
            {
                long sign = 1;
                for (int i = 0; i < k; i++)
                {
                    char ch = term.Letter(controls[i]);
                    if (ch is not ('I' or 'Z')) throw new InvalidOperationException($"a control's letter is not on Z: {term.ToString(n)}");
                    if (ch == 'Z' && ((sg >> i) & 1) == 1) sign = -sign;
                }
                var letters = new string(rest.Select(term.Letter).ToArray());
                if (letters.All(ch => ch == 'I')) { constant[sg] += sign * c; continue; }
                terms[letters] = (terms.TryGetValue(letters, out long o) ? o : 0) + sign * c;
            }
            var jumps = t.Jumps.Where(j => rest.Contains(j.Site)).Select(j => (Array.IndexOf(rest, j.Site), j.Jump, j.Rate));
            // no jump string touches a control (ReadSectors), so each lies on the other sites, renumbered
            var strings = t.StringJumps.Select(j =>
            {
                if (controls.Any(u => j.Jump.Letter(u) != 'I')) throw new InvalidOperationException("a jump string touches a control");
                return (PauliString.Parse(new string(rest.Select(j.Jump.Letter).ToArray())), j.Rate);
            });
            sectors[sg] = new Setting(m, terms.Select(kv => (PauliString.Parse(kv.Key), kv.Value)), jumps, strings,
                Setting.CarriedInputSum);
        }
        string Bits(int sg) => new string(Enumerable.Range(0, k).Select(i => (char)('0' + ((sg >> i) & 1))).ToArray());
        string Xs(int i, int sg) => $"x{rest[i]}.{Bits(sg)}";
        string Ys(int i, int sg) => $"y{rest[i]}.{Bits(sg)}";
        List<(char, long)> Fields(Setting st, int i) => st.H.Where(h => st.Support(h.Term).SequenceEqual(new[] { i }))
            .Select(h => (h.Term.Letter(i), h.Coefficient)).ToList();
        var supports = sectors.SelectMany(Supports).GroupBy(sup => string.Join(",", sup)).Select(g => g.First())
            .OrderBy(sup => string.Join(",", sup), StringComparer.Ordinal).ToList();
        var doneAt = Enumerable.Range(0, m).Select(i => supports.Where(sup => sup.Max() == i).ToList()).ToList();
        // the jump strings are the same in every sector (no control is under one)
        var jumpSupports = sectors[0].JumpSupports();
        var jumpsDoneAt = Enumerable.Range(0, m).Select(i => jumpSupports.Where(sup => sup.Max() == i).ToList()).ToList();
        var hams = new Dictionary<(int, string), Gauss[,]>();
        Gauss[,] Ham(int sg, int[] sup)
        {
            var key = (sg, string.Join(",", sup));
            if (!hams.TryGetValue(key, out var h)) hams[key] = h = HamiltonianOn(sectors[sg], sup);
            return h;
        }
        foreach (bool transposed in Branches(branch))
            for (int code = 0; code < 1 << (2 * k); code++)
            {
                int flipA = 0, flipB = 0;
                for (int i = 0; i < k; i++)
                {
                    if (((code >> (2 * i)) & 1) == 1) flipA |= 1 << i;
                    if (((code >> (2 * i + 1)) & 1) == 1) flipB |= 1 << i;
                }
                // every block (ket sg, bra tg): the sectors A and B sit on, and the target block
                var blocks = new List<(int Sg, int Tg, int A, int B, int Ts, int Tt)>();
                bool fits = true;
                for (int sg = 0; sg < nb && fits; sg++)
                    for (int tg = 0; tg < nb && fits; tg++)
                    {
                        int a = transposed ? tg : sg, b = transposed ? sg : tg;
                        int ts = a ^ flipA, tt = b ^ flipB;
                        long src = constant[sg] - constant[tg], tgt = constant[ts] - constant[tt];
                        fits = rel == Relation.Pi ? src == -tgt : src == tgt;
                        blocks.Add((sg, tg, a, b, ts, tt));
                    }
                if (!fits) continue;
                var allowed = new List<List<((Kind A, Kind B) K, List<Binomial> Eqs)>>();
                for (int i = 0; i < m; i++)
                {
                    var site = t.Jumps.Where(j => j.Site == rest[i]).Select(j => (j.Jump, j.Rate)).ToList();
                    var opts = new List<((Kind, Kind), List<Binomial>)>();
                    foreach (var (ka, kb) in KindPairs)
                    {
                        var eqs = new List<Binomial>();
                        bool ok = true;
                        foreach (var bl in blocks)
                        {
                            var from = TracelessTimesEight(SiteTimesTwo(Fields(sectors[bl.Sg], i), site, Fields(sectors[bl.Tg], i)));
                            var to = TracelessTimesEight(SiteTimesTwo(Fields(sectors[bl.Ts], i), site, Fields(sectors[bl.Tt], i)));
                            try
                            {
                                var b = SiteEquations(new[] { (from, to) }, rel, ka, kb, transposed, Xs(i, bl.A), Ys(i, bl.B), $"site {rest[i]}");
                                if (b is null) { ok = false; break; }
                                eqs.AddRange(b);
                            }
                            catch (SilentException) { ok = false; break; }
                        }
                        if (ok) opts.Add(((ka, kb), eqs));
                    }
                    allowed.Add(opts);
                }
                if (allowed.Any(o => o.Count == 0)) continue;
                var choice = new int[m];

                List<Binomial>? Equations(int upto)
                {
                    var eqs = new List<Binomial>();
                    for (int i = 0; i <= upto; i++)
                    {
                        eqs.AddRange(allowed[i][choice[i]].Eqs);
                        foreach (var sup in doneAt[i])
                        {
                            string where = $"support {{{string.Join(", ", sup.Select(q => rest[q]))}}}";
                            foreach (var (a, ts) in blocks.Select(bl => (bl.A, bl.Ts)).Distinct())
                            {
                                var e = SupportEquations(Ham(a, sup), Ham(ts, sup), rel, transposed, sup.Select(q => allowed[q][choice[q]].K.A).ToList(),
                                    sup.Select(q => Xs(q, a)).ToList(), left: true, $"{where}, left");
                                if (e is null) return null;
                                eqs.AddRange(e);
                            }
                            foreach (var (b, tt) in blocks.Select(bl => (bl.B, bl.Tt)).Distinct())
                            {
                                var e = SupportEquations(Ham(b, sup), Ham(tt, sup), rel, transposed, sup.Select(q => allowed[q][choice[q]].K.B).ToList(),
                                    sup.Select(q => Ys(q, b)).ToList(), left: false, $"{where}, right");
                                if (e is null) return null;
                                eqs.AddRange(e);
                            }
                        }
                        // a jump string acts on ket and bra at once: in the block (sigma, tau) its turns are the left
                        // ones of A's sector and the right ones of B's
                        foreach (var sup in jumpsDoneAt[i])
                        {
                            string where = $"jump support {{{string.Join(", ", sup.Select(q => rest[q]))}}}";
                            var js = JumpsOn(sectors[0], sup);
                            foreach (var (a, b) in blocks.Select(bl => (bl.A, bl.B)).Distinct())
                            {
                                var e = JumpSupportEquations(js, js, sup, rel, transposed, sup.Select(q => allowed[q][choice[q]].K).ToList(),
                                    sup.Select(q => Xs(q, a)).ToList(), sup.Select(q => Ys(q, b)).ToList(), where);
                                if (e is null) return null;
                                eqs.AddRange(e);
                            }
                        }
                    }
                    return eqs;
                }

                List<string> Unknowns(int upto) => Enumerable.Range(0, upto + 1)
                    .SelectMany(i => Enumerable.Range(0, nb).SelectMany(sg => new[] { Xs(i, sg), Ys(i, sg) })).ToList();

                // The plain diagonal copies holding the identity, left out in this frame too. A control on Z keeps its
                // bit. A control whose letter X or Y is carried onto Z sees the plain diagonal factors as span{I, X} or
                // span{I, Y}, reached by its kept or flipped bit together with the per-block scalars on the sectors,
                // which are copies wherever the control is one (H keeps its letter, no jump touches it); the factors on
                // the other sites must then not depend on its bit. The other sites as in PlainGaugeInFrame, in every
                // sector. On the all-Z word: kept bits and diagonal factors, nothing pinned.
                bool PlainGauge()
                {
                    int turnedBits = 0;
                    for (int c = 0; c < k; c++)
                    {
                        if (axes[controls[c]] != 'Z') turnedBits |= 1 << c;
                        else if ((((flipA | flipB) >> c) & 1) == 1) return false;
                    }
                    var pins = new List<Binomial>();
                    for (int q = 0; q < m; q++)
                    {
                        char a = axes[rest[q]];
                        var kk = allowed[q][choice[q]].K;
                        if (a == 'Z' && kk != (Kind.Diagonal, Kind.Diagonal)) return false;
                        for (int sg = 0; sg < nb; sg++)
                        {
                            if (a != 'Z')
                            {
                                pins.Add(GroupPin(Xs(q, sg), GroupTurn(a, kk.A)));
                                pins.Add(GroupPin(Ys(q, sg), GroupTurn(a, kk.B)));
                            }
                            else if ((sg & turnedBits) != 0)
                            {
                                pins.Add(GroupRatio(Xs(q, sg), Xs(q, sg & ~turnedBits)));
                                pins.Add(GroupRatio(Ys(q, sg), Ys(q, sg & ~turnedBits)));
                            }
                        }
                    }
                    if (pins.Count == 0) return true;
                    var reduced = Binomials.Solve(Equations(m - 1)!, Unknowns(m - 1))!;
                    return pins.All(p => Binomials.Implies(reduced, p));
                }

                bool Rec(int i)
                {
                    if (i == m) return !(rel == Relation.Copy && !transposed && PlainGauge());
                    for (int ci = 0; ci < allowed[i].Count; ci++)
                    {
                        choice[i] = ci;
                        var eqs = Equations(i);
                        if (eqs is null || Binomials.Solve(eqs, Unknowns(i)) is null) continue;
                        if (Rec(i + 1)) return true;
                    }
                    return false;
                }

                if (!Rec(0)) continue;
                var all = Equations(m - 1)!;
                var reduced = Binomials.Solve(all, Unknowns(m - 1))!;
                var kinds = new (Kind A, Kind B)[n];
                for (int i = 0; i < k; i++)
                    kinds[controls[i]] = (((flipA >> i) & 1) == 1 ? Kind.AntiDiagonal : Kind.Diagonal, ((flipB >> i) & 1) == 1 ? Kind.AntiDiagonal : Kind.Diagonal);
                for (int i = 0; i < m; i++) kinds[rest[i]] = allowed[i][choice[i]].K;
                return new Reading(transposed, kinds, reduced, all, Controls: controls);
            }
        return null;
    }

    // A sandwich between two settings on the same sites, E·L(from)·E^-1 = T(L(to)) - c, c fixed by the traces (for a
    // copy, c = (Tr L(to) - Tr L(from))/4^N, the spectra the same up to that shift). The per-site constants cancel in
    // the sum, so the binomial reading of each site table and each support decides it as for one setting; the plain
    // diagonal copies count here, since between two settings they are not the identity's group. The first use: F137's
    // exchange of loss and gain, X on every site carrying L(H, loss) onto L(X^N·H·X^N, gain).
    public static Reading? ReadBetween(Setting from, Setting to, Relation rel, bool? branch = null)
    {
        if (from.N != to.N) throw new ArgumentException("the two settings sit on the same number of sites", nameof(to));
        return Between(from, to, null, rel, branch, same: false);
    }

    // A sandwich after a relabelling of the sites, E·P_pi carrying L onto T(L) - c, P_pi moving site l to pi[l]: the
    // sandwich then carries L of the relabelled setting onto T(L) of the setting itself. The relabellings asked are
    // the automorphisms of the setting's supports other than the identity (on a chain the reversal, on a ring its
    // rotations and reflections), and the first that reads is returned; null when none does. A site l may go to v only
    // when site l's table can be carried onto site v's alone (a necessary condition, so nothing is lost), which keeps
    // the enumeration small where the supports alone do not (fields only, a complete graph).
    public static Reading? ReadRelabelled(Setting s, Relation rel, bool? branch = null)
    {
        int n = s.N;
        var pieces = Enumerable.Range(0, n).Select(l => SitePieces(s, l, rateFree: false)).ToList();
        var fits = new bool[n, n];
        for (int l = 0; l < n; l++)
            for (int v = 0; v < n; v++)
                fits[l, v] = SiteFits(pieces[l], pieces[v], rel, branch);
        foreach (var pi in Automorphisms(s, (l, v) => fits[l, v]))
            if (Between(s.Relabelled(pi), s, pi, rel, branch, same: false) is { } r) return r;
        return null;
    }

    // some kinds and branch for which the site equation carrying one site's table onto another's has a solution
    static bool SiteFits(IReadOnlyList<Gauss[,]> from, IReadOnlyList<Gauss[,]> to, Relation rel, bool? branch)
    {
        var pairs = from.Zip(to).ToList();
        foreach (bool transposed in Branches(branch))
            foreach (var (ka, kb) in KindPairs)
            {
                try
                {
                    var eqs = SiteEquations(pairs, rel, ka, kb, transposed, "x", "y", "site");
                    if (eqs is not null && Binomials.Solve(eqs, new[] { "x", "y" }) is not null) return true;
                }
                catch (SilentException) { }
            }
        return false;
    }

    // the permutations pi of the sites, not the identity, that carry the set of supports onto itself, enumerated
    // lazily; allowed(l, v) may forbid sending site l to v
    public static IEnumerable<int[]> Automorphisms(Setting s, Func<int, int, bool>? allowed = null)
    {
        int n = s.N;
        // the supports of H onto supports of H, those of the jump strings onto supports of jump strings
        var families = new[] { Supports(s), s.JumpSupports() }
            .Select(f => (Sets: f, Keys: new HashSet<string>(f.Select(sup => string.Join(",", sup))))).ToList();
        var pi = new int[n];
        var used = new bool[n];
        IEnumerable<int[]> Rec(int l)
        {
            if (l == n)
            {
                if (Enumerable.Range(0, n).Any(q => pi[q] != q)) yield return (int[])pi.Clone();
                yield break;
            }
            for (int v = 0; v < n; v++)
            {
                if (used[v] || (allowed is not null && !allowed(l, v))) continue;
                pi[l] = v;
                used[v] = true;
                bool ok = families.All(f => f.Sets.Where(sup => sup.Max() == l)
                    .All(sup => f.Keys.Contains(string.Join(",", sup.Select(q => pi[q]).OrderBy(q => q)))));
                if (ok)
                    foreach (var p in Rec(l + 1)) yield return p;
                used[v] = false;
            }
        }
        return Rec(0);
    }

    // axes: the frame the setting was turned into (ReadRotated), whose group to leave out is the plain one seen there
    static Reading? Between(Setting from, Setting s, int[]? relabelling, Relation rel, bool? branch, bool same, string? axes = null)
    {
        var branches = Branches(branch);
        int n = s.N;
        var pieces = Enumerable.Range(0, n)
            .Select(l => (IReadOnlyList<(Gauss[,], Gauss[,])>)SitePieces(from, l, rateFree: false).Zip(SitePieces(s, l, rateFree: false)).ToList())
            .ToList();
        var supports = Supports(s).Concat(Supports(from)).GroupBy(sup => string.Join(",", sup)).Select(g => g.First())
            .OrderBy(sup => string.Join(",", sup), StringComparer.Ordinal).ToList();
        var hams = supports.ToDictionary(sup => string.Join(",", sup), sup => HamiltonianOn(s, sup));
        var hamsFrom = supports.ToDictionary(sup => string.Join(",", sup), sup => HamiltonianOn(from, sup));
        var doneAt = Enumerable.Range(0, n).Select(l => supports.Where(sup => sup.Max() == l).ToList()).ToList();
        var jumpSupports = s.JumpSupports().Concat(from.JumpSupports()).GroupBy(sup => string.Join(",", sup)).Select(g => g.First())
            .OrderBy(sup => string.Join(",", sup), StringComparer.Ordinal).ToList();
        var jumpsOn = jumpSupports.ToDictionary(sup => string.Join(",", sup),
            sup => (From: JumpsOn(from, sup), To: JumpsOn(s, sup)));
        var jumpsDoneAt = Enumerable.Range(0, n).Select(l => jumpSupports.Where(sup => sup.Max() == l).ToList()).ToList();
        foreach (bool transposed in branches)
        {
            var allowed = new List<List<((Kind A, Kind B) K, List<Binomial> Eqs)>>();
            for (int l = 0; l < n; l++)
            {
                var opts = new List<((Kind, Kind), List<Binomial>)>();
                foreach (var (ka, kb) in KindPairs)
                {
                    try
                    {
                        var b = SiteEquations(pieces[l], rel, ka, kb, transposed, X(l), Y(l), $"site {l}");
                        if (b is not null) opts.Add(((ka, kb), b));
                    }
                    catch (SilentException) { }
                }
                allowed.Add(opts);
            }
            if (allowed.Any(o => o.Count == 0)) continue;
            var choice = new int[n];

            List<Binomial>? Equations(int upto)
            {
                var eqs = new List<Binomial>();
                for (int l = 0; l <= upto; l++)
                {
                    eqs.AddRange(allowed[l][choice[l]].Eqs);
                    foreach (var sup in doneAt[l])
                    {
                        var h = hams[string.Join(",", sup)];
                        var hf = hamsFrom[string.Join(",", sup)];
                        var a = SupportEquations(hf, h, rel, transposed, sup.Select(q => allowed[q][choice[q]].K.A).ToList(),
                            sup.Select(X).ToList(), left: true, $"support {{{string.Join(", ", sup)}}}, left");
                        var b = SupportEquations(hf, h, rel, transposed, sup.Select(q => allowed[q][choice[q]].K.B).ToList(),
                            sup.Select(Y).ToList(), left: false, $"support {{{string.Join(", ", sup)}}}, right");
                        if (a is null || b is null) return null;
                        eqs.AddRange(a);
                        eqs.AddRange(b);
                    }
                    foreach (var sup in jumpsDoneAt[l])
                    {
                        var (jf, jt) = jumpsOn[string.Join(",", sup)];
                        var e = JumpSupportEquations(jf, jt, sup, rel, transposed, sup.Select(q => allowed[q][choice[q]].K).ToList(),
                            sup.Select(X).ToList(), sup.Select(Y).ToList(), $"jump support {{{string.Join(", ", sup)}}}");
                        if (e is null) return null;
                        eqs.AddRange(e);
                    }
                }
                return eqs;
            }

            List<string> Unknowns(int upto) => Enumerable.Range(0, upto + 1).SelectMany(l => new[] { X(l), Y(l) }).ToList();

            bool Rec(int l)
            {
                if (l == n)
                {
                    if (!same) return true;
                    var kinds = Enumerable.Range(0, n).Select(q => allowed[q][choice[q]].K).ToList();
                    return axes is null
                        ? !Gauge(rel, transposed, kinds)
                        : !(rel == Relation.Copy && !transposed && PlainGaugeInFrame(Binomials.Solve(Equations(n - 1)!, Unknowns(n - 1))!, kinds, axes));
                }
                for (int ci = 0; ci < allowed[l].Count; ci++)
                {
                    choice[l] = ci;
                    var eqs = Equations(l);
                    if (eqs is null || Binomials.Solve(eqs, Unknowns(l)) is null) continue;
                    if (Rec(l + 1)) return true;
                }
                return false;
            }

            if (Rec(0))
            {
                var eqs = Equations(n - 1)!;
                var reduced = Binomials.Solve(eqs, Unknowns(n - 1))!;
                return new Reading(transposed, Enumerable.Range(0, n).Select(l => allowed[l][choice[l]].K).ToList(), reduced, eqs, relabelling);
            }
        }
        return null;
    }

    // ---------------------------------------------------------------- every N

    // Closed: the routes that close (the fewest moduli, every other a multiple of none of them) and the smallest ring;
    // Shape, Period, Transposed, Kinds and System are then the first route's.
    public sealed record Traverse(Shape Shape, int Period, bool Transposed, IReadOnlyList<(Kind A, Kind B)> Kinds,
        Binomials.Reduced System, (int K, GaussBig Num, GaussBig Den)? Turn,
        IReadOnlyList<Closure>? Closures = null, int SmallestRing = 0)
    {
        // a closed traverse: true when a route it read closes a ring of n sites; false means not read here, not that
        // no ring element exists (another shape, a longer period, a ring shorter than SmallestRing)
        public bool Closes(int n)
        {
            if (Closures is null) throw new InvalidOperationException("only a closed traverse reads rings");
            return n >= SmallestRing && Closures.Any(c => n % c.Modulus == 0);
        }

        public IEnumerable<string> Lines()
        {
            if (Closures is { } routes)
            {
                yield return routes.Any(c => c.Modulus == 1)
                    ? $"closed: every ring of N >= {SmallestRing} sites closes"
                    : $"closed: a ring of N >= {SmallestRing} sites closes at least when {string.Join(" or ", routes.Select(c => $"{c.Modulus} | N"))}";
                foreach (var c in routes)
                    foreach (var line in c.Lines()) yield return $"  {line}";
                yield break;
            }
            string form = Transposed ? "A·rho^T·B" : "A·rho·B";
            yield return Shape switch
            {
                Shape.Uniform => $"uniform: rho -> {form}, one map on every site",
                Shape.Turned => $"turned: rho -> {form}, the map turned about Z from site to site by z with " +
                                (Turn is { } t ? $"z^{t.K} = {Binomial.Ratio(t.Num, t.Den)}" : "any z"),
                Shape.Periodic => $"periodic, period {Period}: rho -> {form}",
                _ => $"stepped: rho -> {form}, the turns step from site to site without a turn of the map",
            };
            // the turns as the unknowns of the system printed below: X0 and Y0 on every site (uniform), X0·r^l and
            // Y0·s^l on site l (turned, stepped), Pc and Qc on the sites l with l mod p = c (periodic)
            for (int c = 0; c < Kinds.Count; c++)
            {
                var (x, y) = Shape switch
                {
                    Shape.Uniform => ("X0", "Y0"),
                    Shape.Periodic => ($"P{c}", $"Q{c}"),
                    _ => ("X0·r^l", "Y0·s^l"),
                };
                yield return $"  class {c}: A {Name(Kinds[c].A, x)}, B {Name(Kinds[c].B, y)}";
            }
            foreach (var line in System.Lines()) yield return $"  {line}";
        }
    }

    // One route round a ring: kinds repeating with the period p, the turns of class c on site l = b·p + c stepping from
    // one period to the next, x_l = P_c·r^b and y_l = Q_c·s^b; System is the chain's reduced system in the classes and
    // the steps, and the route closes a ring of N sites at least when Modulus | N (p | N, and r^(N/p) = s^(N/p) = 1 is
    // consistent with System).
    public sealed record Closure(int Modulus, int Period, bool Transposed, IReadOnlyList<(Kind A, Kind B)> Kinds,
        Binomials.Reduced System)
    {
        public IEnumerable<string> Lines()
        {
            string form = Transposed ? "A·rho^T·B" : "A·rho·B";
            string rounds = Period == 1 ? "N" : $"(N/{Period})";
            yield return $"{Modulus} | N: rho -> {form}, period {Period}, the turns stepping by r and s from one period to the next, " +
                         $"r^{rounds} = s^{rounds} = 1";
            for (int c = 0; c < Kinds.Count; c++)
                yield return $"  class {c}: A {Name(Kinds[c].A, $"P{c}·r^b")}, B {Name(Kinds[c].B, $"Q{c}·s^b")}";
            foreach (var line in System.Lines()) yield return $"  {line}";
        }
    }

    // The equations of a repeated cell, read once and laid along its chains. Every site carries the same table and every
    // window the same terms, so for one relation and branch a site's equations depend on its kinds alone, and a support's
    // on its shape (its sites counted from the first), the side and the kinds on it. Where the kinds repeat with a period
    // p, site l = b·p + c carries the turns of class c and, where the turns step, b steps: P_c·r^b on the left and
    // Q_c·s^b on the right. A row holds its exponents in the order P_0, Q_0, ..., P_(p-1), Q_(p-1), then r, s. One object,
    // built with the rates or free of them, serves every relation and both branches, open and closed.
    internal sealed class CellEquations
    {
        readonly Cell cell;
        readonly List<(Gauss[,], Gauss[,])> pieces;
        readonly Dictionary<(Relation, bool, (Kind, Kind)), List<(int X, int Y, Binomials.Constant Constant)>?> sites = new();
        readonly Dictionary<string, Support> shapes = new();
        readonly Dictionary<int, List<(int First, Support Shape)>> chains = new();

        sealed record Support(int[] Offsets, Gauss[,] H)
        {
            public Dictionary<(Relation, bool, bool, int), List<(int Top, int Bottom, Binomials.Constant Constant)>?> Read { get; } = new();
        }

        public CellEquations(Cell cell, bool rateFree = false)
        {
            this.cell = cell.Normalized();
            pieces = Pieces(this.cell.Fields, this.cell.Jumps, rateFree).Select(q => (q, q)).ToList();
        }

        public int Span => cell.Span;
        public int SmallestRing => cell.SmallestRing;

        // the kinds a site allows: its equations have no entry without a nonzero solution and none past two monomials
        public List<(Kind, Kind)> Allowed(Relation rel, bool transposed)
            => KindPairs.Where(k => Site(rel, transposed, k) is not null).ToList();

        List<(int X, int Y, Binomials.Constant Constant)>? Site(Relation rel, bool transposed, (Kind A, Kind B) kinds)
        {
            if (sites.TryGetValue((rel, transposed, kinds), out var rows)) return rows;
            try
            {
                rows = SiteEquations(pieces, rel, kinds.A, kinds.B, transposed, "x", "y", "site")?.Select(b =>
                    (b.Exponents.GetValueOrDefault("x"), b.Exponents.GetValueOrDefault("y"), new Binomials.Constant(b.Num, b.Den))).ToList();
            }
            catch (SilentException) { }
            return sites[(rel, transposed, kinds)] = rows;
        }

        // the supports of the chain of this length, in the order a setting's supports are read
        List<(int First, Support Shape)> Supported(int length)
        {
            if (chains.TryGetValue(length, out var laid)) return laid;
            var chain = cell.Chain(length);
            return chains[length] = Supports(chain).Select(sup =>
            {
                var offsets = sup.Select(q => q - sup[0]).ToArray();
                string key = string.Join(",", offsets);
                if (!shapes.TryGetValue(key, out var shape)) shapes[key] = shape = new Support(offsets, HamiltonianOn(chain, sup));
                return (sup[0], shape);
            }).ToList();
        }

        List<(int Top, int Bottom, Binomials.Constant Constant)>? Side(Support shape, Relation rel, bool transposed, bool left, int flips)
        {
            if (shape.Read.TryGetValue((rel, transposed, left, flips), out var rows)) return rows;
            return shape.Read[(rel, transposed, left, flips)] = SupportRows(shape.H, shape.H, rel, transposed, flips, left)?
                .Select(r => (r.Top, r.Bottom, new Binomials.Constant(r.Num, r.Den))).ToList();
        }

        // The rows of the chain of `length` sites whose kinds, each one the site allows, repeat with the pattern: the sites
        // first, then the supports, left before right; null where a support has an entry without a nonzero solution.
        // more: further unknowns after the steps, which no row of the chain holds.
        public IEnumerable<Binomials.Row>? Lay(Relation rel, bool transposed, IReadOnlyList<(Kind A, Kind B)> pattern, int length, bool steps,
            int more = 0)
        {
            int p = pattern.Count, unknowns = 2 * p + (steps ? 2 : 0) + more;
            var supports = Supported(length);
            var read = new List<(int Top, int Bottom, Binomials.Constant Constant)>[2 * supports.Count];
            for (int i = 0; i < supports.Count; i++)
            {
                var (first, shape) = supports[i];
                int flipsA = 0, flipsB = 0;
                foreach (int o in shape.Offsets)
                {
                    var (a, b) = pattern[(first + o) % p];
                    flipsA = 2 * flipsA + (a == Kind.AntiDiagonal ? 1 : 0);
                    flipsB = 2 * flipsB + (b == Kind.AntiDiagonal ? 1 : 0);
                }
                if (Side(shape, rel, transposed, true, flipsA) is not { } onLeft || Side(shape, rel, transposed, false, flipsB) is not { } onRight)
                    return null;
                (read[2 * i], read[2 * i + 1]) = (onLeft, onRight);
            }
            return Rows();

            IEnumerable<Binomials.Row> Rows()
            {
                for (int l = 0; l < length; l++)
                    foreach (var (x, y, constant) in Site(rel, transposed, pattern[l % p])!)
                    {
                        var e = new int[unknowns];
                        Put(e, l, 0, x);
                        Put(e, l, 1, y);
                        yield return new Binomials.Row(e, constant);
                    }
                for (int i = 0; i < read.Length; i++)
                {
                    var (first, shape) = supports[i / 2];
                    int k = shape.Offsets.Length;
                    foreach (var (top, bottom, constant) in read[i])
                    {
                        var e = new int[unknowns];
                        for (int q = 0; q < k; q++) Put(e, first + shape.Offsets[q], i % 2, Exponent(top, bottom, k, q));
                        yield return new Binomials.Row(e, constant);
                    }
                }
            }

            void Put(int[] e, int site, int side, int exponent)
            {
                e[2 * (site % p) + side] += exponent;
                if (steps) e[2 * p + side] += exponent * (site / p);
            }
        }
    }

    // The relations a turn about Z by z (|z| = 1) imposes on the steps: Ad_u, u = diag(1, z), leaves a diagonal left
    // factor of a plain sandwich and an anti-diagonal one of a transposed sandwich unchanged, and multiplies the others'
    // turns by z^-2 (plain, either side) or z^2 (transposed, left) and z^-2 (transposed, right).
    // The two rows stand over X0, Y0, r, s, z.
    static Binomials.Row[] TurnRelations(bool transposed, (Kind A, Kind B) k)
    {
        int left = !transposed ? (k.A == Kind.Diagonal ? 0 : 2) : k.A == Kind.Diagonal ? -2 : 0;
        int right = !transposed ? (k.B == Kind.Diagonal ? 0 : 2) : k.B == Kind.Diagonal ? 2 : 0;
        return new Binomials.Row[]
        {
            new(new[] { 0, 0, 1, 0, left }, Binomials.Constant.One),
            new(new[] { 0, 0, 0, 1, right }, Binomials.Constant.One),
        };
    }

    // A chain built from one repeated cell, read from the letters for every length (open chains), or null when the
    // letters are silent. rateFree: the element must hold at every rate of every channel. branch: as in Read. closed:
    // the rings of the cell instead, read for every N as the closed traverse (ClosedTraverse), periods up to maxPeriod
    // and at most (13 - Span)/2. On open chains a period p is read on a chain of p + Span - 1 sites, so periods up to
    // maxPeriod and at most 13 - Span, a setting holding twelve sites; the uniform, turned and stepped readings take a chain of
    // Span + 1 sites, so a cell of twelve sites or more can be refused there.
    public static Traverse? EveryN(Cell cell, Relation rel, bool rateFree = false, int maxPeriod = 4, bool? branch = null,
        bool closed = false) => EveryN(new CellEquations(cell, rateFree), rel, maxPeriod, branch, closed);

    // The same from a cell's equations, which several readings of one cell share (the sieve asks up to four).
    internal static Traverse? EveryN(CellEquations cell, Relation rel, int maxPeriod = 4, bool? branch = null, bool closed = false)
    {
        var branches = Branches(branch);
        int span = cell.Span;
        var allowed = branches.ToDictionary(transposed => transposed, transposed => cell.Allowed(rel, transposed));
        if (closed) return ClosedTraverse(cell, rel, branches, allowed, Math.Min(maxPeriod, (13 - span) / 2));
        int length = span + 1;
        var geo = new List<(bool Tr, (Kind A, Kind B)[] K)>();
        foreach (bool transposed in branches)
            foreach (var kp in allowed[transposed])
                if (!Gauge(rel, transposed, new[] { kp }) && cell.Lay(rel, transposed, new[] { kp }, length, steps: true) is not null)
                    geo.Add((transposed, new[] { kp }));
        foreach (var (tr, kp) in geo)
        {
            // uniform: the steps are 1, so the system is read in the turns alone
            var red = Binomials.Solve(cell.Lay(rel, tr, kp, length, steps: false)!, new[] { "X0", "Y0" });
            if (red is not null) return new Traverse(Shape.Uniform, 1, tr, kp, red, null);
        }
        Traverse? stepped = null;
        foreach (var (tr, kp) in geo)
        {
            var red = Binomials.Solve(cell.Lay(rel, tr, kp, length, steps: true)!, new[] { "X0", "Y0", "r", "s" });
            if (red is null) continue;
            var turned = Binomials.Solve(cell.Lay(rel, tr, kp, length, steps: true, more: 1)!.Concat(TurnRelations(tr, kp[0])),
                new[] { "X0", "Y0", "r", "s", "z" });
            if (turned is not null)
            {
                var alone = turned.Alone("z");
                if (alone is null || alone.Value.Num.Norm == alone.Value.Den.Norm)
                    return new Traverse(Shape.Turned, 1, tr, kp, turned, alone);
            }
            stepped ??= new Traverse(Shape.Stepped, 1, tr, kp, red, null);
        }
        for (int p = 2; p <= Math.Min(maxPeriod, 13 - span); p++)
        {
            int len = p + span - 1;
            var classes = Enumerable.Range(0, p).SelectMany(c => new[] { $"P{c}", $"Q{c}" }).ToList();
            foreach (bool transposed in branches)
                foreach (var pattern in Patterns(allowed[transposed], p))
                {
                    if (Gauge(rel, transposed, pattern)) continue;
                    if (cell.Lay(rel, transposed, pattern, len, steps: false) is not { } eqs) continue;
                    if (Binomials.Solve(eqs, classes) is { } red) return new Traverse(Shape.Periodic, p, transposed, pattern, red, null);
                }
        }
        return stepped;
    }

    // ---------------------------------------------------------------- the closed traverse
    //
    // A ring of N sites built from the cell. Round a ring the turns must come back to themselves, so on every route
    // (kinds repeating with a period p, the turns stepping by r and s from one period to the next) the ring closes
    // when p | N and r^(N/p) = s^(N/p) = 1 is consistent with the chain's system: the reading for every N is the
    // traverse's misclosure. Only this direction is argued; that a ring's wrap equations force the closure back is
    // not. The chain of 2p + Span - 1 sites holds every window at every start c < p and again at
    // c + p, one period further, so on a ring the window at any start reads the same equation as at its start modulo p,
    // shifted by a power of the steps the chain already sets to one, and every site the same site table; a support
    // several windows share (a short ring) carries their sum, and an equation linear in the support's Hamiltonian that
    // each window meets the sum meets too.
    //
    // Which N, exactly and for every N: the rows of the reduced system whose pivot is a step hold the steps alone (the
    // elimination runs over the classes first), and they span the lattice Lambda of the steps' exponents left by every
    // relation free of the classes, their constants a character chi on it. The closure r^k = s^k = 1 is consistent
    // exactly when chi is 1 on Lambda ∩ kZ², which holds for some k only if chi takes roots of unity, and the only roots
    // of unity among Gaussian rationals are ±1 and ±i. In a Smith basis b_i of Lambda, b_i = d_i·e_i in a basis e_i of
    // Z², the condition reads ord(chi(b_i)) | k / gcd(d_i, k), with ord dividing 4: so the k that close are the
    // multiples of one power of two, at most 4 times the power of two in the product of the d_i (the index the step rows
    // give, or the gcd of the one step row), and it is found by trying k = 1, 2, 4, ... up to that bound. A route closes
    // on the N with p·k | N; the traverse keeps the fewest moduli.
    //
    // A missing N is not decided here: a ring may carry a product of another shape (turns neither stepping nor
    // repeating) or of a period past the ones read (the chain of 2p + Span - 1 sites must fit the twelve a setting
    // holds, so p stops at (13 - Span)/2), and Read on the ring itself decides it, up to the twelve sites a setting
    // holds.
    static Traverse? ClosedTraverse(CellEquations cell, Relation rel, bool[] branches, Dictionary<bool, List<(Kind, Kind)>> allowed, int maxPeriod)
    {
        var found = new List<Closure>();
        for (int p = 1; p <= maxPeriod; p++)
        {
            int len = 2 * p + cell.Span - 1;
            var unknowns = Enumerable.Range(0, p).SelectMany(c => new[] { $"P{c}", $"Q{c}" }).Concat(new[] { "r", "s" }).ToList();
            foreach (bool transposed in branches)
                foreach (var pattern in Patterns(allowed[transposed], p))
                {
                    if (Gauge(rel, transposed, pattern)) continue;
                    if (cell.Lay(rel, transposed, pattern, len, steps: true) is not { } g) continue;
                    if (Binomials.Solve(g, unknowns) is not { } red) continue;
                    if (Rounds(red, g, unknowns) is { } k) found.Add(new Closure(p * k, p, transposed, pattern, red));
                }
        }
        var kept = new List<Closure>();
        foreach (var c in found.OrderBy(c => c.Modulus).ThenBy(c => c.Period))
            if (!kept.Any(k => c.Modulus % k.Modulus == 0)) kept.Add(c);
        if (kept.Count == 0) return null;
        var first = kept[0];
        return new Traverse(Shape.Closed, first.Period, first.Transposed, first.Kinds, first.System, null, kept, cell.SmallestRing);
    }

    // the fewest periods k round the ring with r^k = s^k = 1 consistent (a power of two), or null when no k is
    static int? Rounds(Binomials.Reduced red, IEnumerable<Binomials.Row> g, List<string> unknowns)
    {
        int ir = unknowns.Count - 2, js = unknowns.Count - 1;
        var steps = Enumerable.Range(0, red.Exponents.Count).Where(i => red.Pivots[i] >= ir).Select(i => red.Exponents[i]).ToList();
        long index = steps.Count switch
        {
            0 => 1,
            1 => (long)global::System.Numerics.BigInteger.GreatestCommonDivisor(steps[0][ir], steps[0][js]),
            _ => (long)steps[0][ir] * steps[1][js],
        };
        int bound = 2;
        for (long v = Math.Abs(index); v % 2 == 0; v /= 2) bound++;
        for (int a = 0, k = 1; a <= bound; a++, k *= 2)
            if (Binomials.Solve(g.Append(Power(ir, k)).Append(Power(js, k)), unknowns) is not null) return k;
        return null;

        Binomials.Row Power(int step, int k)                                    // step^k = 1
        {
            var e = new int[unknowns.Count];
            e[step] = k;
            return new Binomials.Row(e, Binomials.Constant.One);
        }
    }

    static IEnumerable<IReadOnlyList<(Kind, Kind)>> Patterns(IReadOnlyList<(Kind, Kind)> options, int p)
    {
        if (p == 0)
        {
            yield return Array.Empty<(Kind, Kind)>();
            yield break;
        }
        foreach (var head in options)
            foreach (var tail in Patterns(options, p - 1))
                yield return new[] { head }.Concat(tail).ToList();
    }
}
