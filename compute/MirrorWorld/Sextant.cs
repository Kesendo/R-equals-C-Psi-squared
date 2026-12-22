namespace MirrorWorld;

using System.Numerics;
using static MirrorWorld.LetterCube;

// The sextant (built 2026-10-14 beside docs/THE_ONE_SQUARE.md §9; the name is Tom's). Why the name: a sextant brings two
// images into coincidence through two mirrors and reads off the angle at which they meet. This object sets the image
// S L S^-1 of a move beside L and beside -L^dagger - c and -L - c, reports whether they coincide, and reads off c, the
// offset at which they do. It reads a setting against the letter cube: given H in Pauli strings with integer coefficients, one-site jumps and jump strings (Pauli
// strings on two or more sites, the sodium nucleus's ZZ, ZX and ZY among them) with integer rates (1 to 6 sites), it
// holds the generator exactly in the string basis, its Hamiltonian part and its dissipator apart, and asks
// every move of the cube the relation form of §9's two questions on the full generator: a copy (S L S^-1 = L), the
// reflection of §9 (S L S^-1 = -L^dagger - c, F158's far end), the reflection of F1's Pi (S L S^-1 = -L - c), or
// neither, c fixed by the trace; the readings on L_H and on the dissipator annotate the verdict. Its search asks the
// whole one-site closure, uniform on every site. It reproduces §9 under Z dephasing (R and the shift by Y^N reflect,
// the transpose followed by R is Pi_Z), under loss (a copy keeps the arrow, S_XY reflects) and in a thermal bath,
// where the search finds S_XY times the copies as the only reflections by itself.
//
// Its decision has two exact answers and two that are not. WITNESSED: an element of the closure reflects (a yes, exact
// at this N), or there are no jumps, where -L^dagger = L and the identity reflects with c = 0, or every jump at a
// nonzero rate is a Pauli letter or a jump string at a positive rate (F158's hypothesis, a zero rate removing its
// jump) and EndCount's verdict is an exact palindrome; there the element can
// sit outside the closure, a site-dependent string (EndCount's colouring) or a product with a turned letter such as
// X⊗Z⊗(Y − 2X), whose angle the couplings set; or there are no jump strings and every jump at a nonzero rate lies
// along an integer axis n·σ at a positive rate, where F158 holds as well, and a colour on the circle, a product of
// one-site letters m·σ perpendicular
// to the watched axes, commutes with H, its letters possibly between the Pauli letters ((X + Y - Z)⊗Y for -3XX + 3YX
// under X + Z dephasing at (2, 1)); or the theodolite reads a sandwich A·ρ^(T)·B of monomial factors,
// site-local, after a relabelling of the sites that keeps the supports, in a frame carrying one axis per site onto
// Z, or conditioned on the bits of unwatched sites whose letter H conserves, carrying L to -L^dagger - c or to -L - c
// (its binomial system has a solution in nonzero complex numbers, decided exactly, so the element exists, with turns
// that may be roots and may differ from site to site, outside the uniform closure); or F169's colour law holds an
// admitted colour. OBSTRUCTED: an exact broken EndCount verdict there (F158's necessity), F169's colour law where it
// holds (Heisenberg bonds and fields on a connected graph, one integer axis watched on every site, no jump strings)
// finding no admitted colour, or an odd centred trace Tr((L + c/2)^m) not zero, so no
// element of any kind, inside the search or outside it, reflects (a no, exact): the fifth one read off the triangles
// as an integer where F137's closed form applies (FluxAreaFifth, asked before anything is searched and only without
// jump strings), otherwise the traces modulo a prime. SYMMETRIC-MOD-P: every odd trace up
// to the dimension vanishes modulo the two fixed primes and no element of the closure reflects; evidence that the
// spectrum is symmetric, not a proof (the integers could be multiples of both primes), and even a symmetric spectrum is
// a pairing, not yet an element (Jordan blocks).
// OPEN: the traces were read below the dimension and none obstructs. A failed search alone is never a no.
//
// The traces are the moment route the repo already holds: Hardness.OddPowerSums (F117's trace face, odd power sums
// of the recentred A + gamma Q under Z dephasing), F120's moment tower (docs/proofs/PROOF_MOMENT_TOWER_PUMP_CHANNEL.md)
// and the third-moment row of experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md. Its fence holds here too: the traces
// decide the pairing of the complex spectrum, not whether the rates (real parts) alone pair. The reflection logic uses
// that L is real in the Pauli basis (it preserves Hermiticity), so its spectrum is closed under conjugation.
//
// Parent: the letter cube. Everything the sextant reads with (coordinates, heights, steps, arrows, the moves) is the
// cube's and inherited; its own are the verdict, the search, the decision, the sectors (beside the decision, a shift
// that is one number on each of several sectors, each pairing about its own centre, below), the intertwining (a
// sandwich sum set beside two settings, the relation for a map with a kernel, below) and the reading at every value
// (below a witness, the inputs of the setting line whose parts one element carries alone, at the end of this file).
// Under F158's hypothesis the decision asks EndCount (a sibling under the frame, not a parent; an unwatched site's jump
// is dropped, as F158 section (a) says), then, without jump strings, the colours on the circle for jumps along any
// integer axis, and past them the theodolite (a sibling under the cube), so the zone left SYMMETRIC-MOD-P holds
// settings whose element is neither in the uniform closure, nor, in a setting without jump strings, a colour of the
// candidates read off the sites, nor a sandwich of monomial factors, site-local, relabelled, in a frame carrying one
// axis per site onto Z or conditioned on unwatched bits, and settings of Pauli letters and jump strings whose end count
// stays a rank reading or Undecided.
//
// Deliberately outside: spectra (the verdicts are exact identities of the generator, no eigensolver), site
// permutations in the closure search (EndCount.SymmetryElement holds the half-turn composed with one, the theodolite
// the relabellings that keep the supports), non-uniform moves beyond what a caller builds by hand and the sectors'
// left multiplications by Pauli strings.
//
// Words, fenced at the door: "reflection" here is the generator relation, not the chain's site reversal or Seed's
// reflection seat; "copy" is a move commuting with L; "setting" is the system read, not a configuration of MirrorWorld's
// running engine; "verdict" and Sextant.Reading are a move's reading against a setting, not EndCount's palindrome
// verdict and its Reading.
public sealed class Sextant : GameObject
{
    // F158's hypothesis on the jumps: every one a Pauli letter or a jump string at a positive rate. A zero rate removes
    // its jump (F158 section (a), EndCount's header), so an unwatched site is read with fewer jumps, its letter
    // conserved or not. There the end count decides the palindrome about -sigma, and its exact readings are the
    // sextant's exact answers; a rank reading, or an undecided one, is not taken. The jumps go to EndCount as strings, the one-site jumps in
    // the order of s.Jumps and then the jump strings in the order of s.StringJumps.
    static Decision? EndCountReading(Setting s)
    {
        if (CountOf(s) is not { } count) return null;
        var reading = count.Verdict();
        if (!EndCount.IsExact(reading)) return null;
        long c = 2 * (s.Jumps.Sum(j => j.Rate) + s.StringJumps.Sum(j => j.Rate));
        string words = EndCountInWords(count, reading, count.Jumps, s.N);
        return EndCount.IsPalindrome(reading)
            ? new Decision(Palindrome.Witnessed, $"F158, the end count: {words} ({reading}; c = {c}; no element of the closure reflects, the element sits outside it)")
            : new Decision(Palindrome.Obstructed, $"F158, the end count: {words} ({reading}; c = {c})");
    }

    // The end count of a setting where F158's hypothesis holds, every jump at a nonzero rate a Pauli letter or a jump
    // string at a positive rate and at least one of them, and null elsewhere: the reader of row 4, asked by the decision
    // and by the reading at every value alike.
    static EndCount? CountOf(Setting s)
    {
        var letters = new List<string>();
        foreach (var (site, jump, rate) in s.Jumps)
        {
            char? letter = "XYZ".Cast<char?>().FirstOrDefault(c => SameMatrix(jump, LetterMatrix(c!.Value)));
            if (rate == 0) continue;
            if (letter is null || rate < 0) return null;
            letters.Add(new string(Enumerable.Range(0, s.N).Select(l => l == site ? letter.Value : 'I').ToArray()));
        }
        foreach (var (j, rate) in s.StringJumps)
        {
            if (rate < 0) return null;
            letters.Add(j.ToString(s.N));
        }
        if (letters.Count == 0) return null;
        return new EndCount(new World(), s.N, s.H.Select(h => (h.Term.ToString(s.N), h.Coefficient)).ToList(), letters);
    }

    // An exact reading of the end count in words, its own name printed after it. The clauses are the readings' comments
    // in EndCount and F158's statement (docs/ANALYTICAL_FORMULAS.md): the eigenvectors of L at 0 are the near end, ker L,
    // those at -c = -2·sigma the far end, ker(L + c), and the spectrum pairs exactly when the two have the same dimension;
    // an invertible element of the far end carries L to -L^dagger - c by multiplication from the left. Why every word in
    // H and the jumps with an odd number of jump factors is traceless where the spectrum pairs is section (f5) of
    // docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md. The odd word names a jump A_i by its place among the letters handed
    // to EndCount, here in the order of s.Jumps with every jump at rate zero skipped, which shifts the places after it,
    // and then the jump strings; the line names that jump and its site, or a jump string's sites, and prints the far
    // element W as its integer combination of strings.
    static string EndCountInWords(EndCount count, EndCount.Reading reading, IReadOnlyList<string> letters, int n)
    {
        switch (reading)
        {
            case EndCount.Reading.PalindromeByColour:
                string g = count.Colourings()[0].ToString(n);
                return $"the Pauli string {g} commutes with every Pauli string of H and anticommutes with every jump at a nonzero rate, so rho -> {g}·rho carries L to -L^dagger - c";
            case EndCount.Reading.BrokenByWord:
                string name = count.Word()!.Word;
                string word = name.Replace("H^1·", "H·");
                for (int i = letters.Count - 1; i >= 0; i--) word = word.Replace($"A{i}", letters[i]);
                string jump = letters[int.Parse(name[(name.LastIndexOf('A') + 1)..])];             // one jump factor: maxJumps 1
                var on = Enumerable.Range(0, n).Where(l => jump[l] != 'I').ToList();
                string sites = on.Count == 1 ? $"site {on[0]}" : $"sites {string.Join(", ", on.Take(on.Count - 1))} and {on[^1]}";
                return $"Tr({word}) is not zero, {jump} a jump on {sites}; by F158 every word in H and the jumps at nonzero rates (a product of them in any order) with an odd number of jump factors is traceless when the spectrum pairs, so it does not pair";
            case EndCount.Reading.BrokenByCount:
                return "an upper bound on the number of independent eigenvectors of L at -c lies below a lower bound on their number at 0, so L has fewer at -c than at 0, and by F158 the spectrum does not pair";
            case EndCount.Reading.PalindromeByElement:
                string w = SumOfStrings(count.CertifyingFarElement()!.Value.Element);
                return count.FarElement() is { Check.Certifies: true }
                    ? $"the eigenvectors of L at -c are the multiples of one operator W = {w}, found and checked exactly, which commutes with H, anticommutes with every jump at a nonzero rate and squares to a nonzero multiple of the identity, so rho -> W·rho carries L to -L^dagger - c"
                    : $"the operator W = {w}, an eigenvector of L at -c found and checked exactly, commutes with H, anticommutes with every jump at a nonzero rate and squares to a nonzero multiple of the identity, so rho -> W·rho carries L to -L^dagger - c";
            case EndCount.Reading.PalindromeByCount:
                return "L has at least as many independent eigenvectors at -c, found and checked exactly, as an upper bound on their number at 0, and never more at -c than at 0 (F158's Lemma 3), so the two numbers are equal and by F158 the eigenspace at -c contains an invertible operator W, which commutes with H and anticommutes with every jump at a nonzero rate, and rho -> W·rho carries L to -L^dagger - c";
            case EndCount.Reading.PalindromeByGrammar:
                var (kind, built) = count.GrammarElement()!.Value;
                var sq = count.CheckElement(built).SquareScalar;
                return $"the operator W = {SumOfStrings(built)}, built by the anticommuting-sum grammar (a {kind} element) and checked exactly, commutes with H, anticommutes with every jump at a nonzero rate and is invertible ({(sq.IsZero ? "its matrix of full rank modulo a prime" : $"W·W = {sq}·I")}), so rho -> W·rho carries L to -L^dagger - c";
            default:
                throw new ArgumentOutOfRangeException(nameof(reading), reading, "only an exact reading reaches the decision");
        }
    }

    // An integer combination of Pauli strings as it reads, XZY - 2XZX; endcount read prints a far element with it too.
    internal static string SumOfStrings(IReadOnlyList<(string Letters, long Coefficient)> sum)
    {
        var text = new System.Text.StringBuilder();
        for (int j = 0; j < sum.Count; j++)
        {
            var (letters, c) = sum[j];
            string term = (Math.Abs(c) == 1 ? "" : Math.Abs(c).ToString(System.Globalization.CultureInfo.InvariantCulture)) + letters;
            text.Append(j == 0 ? (c < 0 ? "-" : "") : (c < 0 ? " - " : " + ")).Append(term);
        }
        return text.ToString();
    }

    // F158 on any axis (docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md §(h) proves it for jumps n·σ along any
    // axis): when every jump at a nonzero rate is Hermitian and traceless, n·σ with n an integer vector, at a positive
    // rate, a string of colours on the circle G = ⊗ m_l·σ (experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md, "Colours on
    // the circle"), every m_l perpendicular to the axes watched on its site, anticommutes with every jump and squares
    // to a positive multiple of the identity. If it commutes with H it is an invertible element of F158's far kernel,
    // and rho -> G·rho carries L to -L^dagger - c. The colours are asked among integer vectors read off the setting,
    // with the axes H uses (its factors on every site, one per string on the other sites) and the watched axes of
    // every site, since a bond invariant under a common turn (Heisenberg) asks one colour of a whole component, the
    // normal of the axes of two sites or a field's axis carried to a site without one: on a watched site its axis
    // crossed with the three letters, with those factors and with every watched axis, and the factors' parts
    // perpendicular to it; on an unwatched site the identity, the letters, the factors, their crosses and the crosses
    // of two watched axes. [H, G] = 0 is checked exactly in the string basis, in checked arithmetic (an overflow
    // declines rather than wrapping to a false zero); a silence, including more than 2^16 candidate products, decides
    // nothing. The colours are asked of one-site jumps only: with a jump string the reader is silent, since a colour
    // chosen against the one-site jumps alone can commute with the string (Y⊗Y with the Heisenberg pair under Z light
    // and the jump string XX), and rho -> G·rho then reflects nothing.
    public static IReadOnlyList<(long X, long Y, long Z)>? CircleColour(Setting s)
    {
        if (s.StringJumps.Count > 0) return null;
        var watched = Enumerable.Range(0, s.N).Select(_ => new List<(long, long, long)>()).ToArray();
        foreach (var (site, jump, rate) in s.Jumps)
        {
            if (rate == 0) continue;
            if (rate < 0 || AxisOf(jump) is not { } n) return null;
            watched[site].Add(n);
        }
        if (watched.All(a => a.Count == 0)) return null;
        var letters = new[] { (1L, 0L, 0L), (0L, 1L, 0L), (0L, 0L, 1L) };
        var allWatched = watched.SelectMany(a => a).Distinct().ToList();
        var factors = Enumerable.Range(0, s.N).SelectMany(l => SiteFactors(s, l)).Select(Primitive).Distinct().ToList();
        var candidates = new List<(long, long, long)>[s.N];
        long combos = 1;
        for (int l = 0; l < s.N; l++)
        {
            var raw = new List<(long, long, long)>();
            if (watched[l].Count == 0)
            {
                raw.Add((0, 0, 0));
                raw.AddRange(letters.Concat(factors));
                foreach (var a in factors) foreach (var b in factors) raw.Add(Cross(a, b));
                foreach (var a in allWatched) foreach (var b in allWatched) raw.Add(Cross(a, b));
            }
            else
            {
                var n = watched[l][0];
                foreach (var v in letters.Concat(factors).Concat(allWatched)) raw.Add(Cross(n, v));
                foreach (var v in factors) raw.Add(Cross(n, Cross(n, v)));
            }
            int site = l;
            candidates[l] = raw.Select(Primitive).Distinct()
                .Where(v => watched[site].Count == 0 || (v != (0, 0, 0) && watched[site].All(n => Dot(n, v) == 0))).ToList();
            if (candidates[l].Count == 0) return null;
            combos *= candidates[l].Count;
        }
        if (combos > 1 << 16) return null;
        var pick = new int[s.N];
        for (long c = 0; c < combos; c++)
        {
            long rest = c;
            for (int l = 0; l < s.N; l++) { pick[l] = (int)(rest % candidates[l].Count); rest /= candidates[l].Count; }
            var colour = Enumerable.Range(0, s.N).Select(l => candidates[l][pick[l]]).ToList();
            try { if (CommutesWithH(s, colour)) return colour; }
            catch (OverflowException) { return null; }
        }
        return null;
    }

    static (long, long, long)? AxisOf(Gauss[,] j)
    {
        if (j[0, 0].Im != 0 || j[1, 1] != -j[0, 0] || j[0, 1] != j[1, 0].Conj) return null;
        var n = (j[1, 0].Re, j[1, 0].Im, j[0, 0].Re);
        return n == (0, 0, 0) ? null : n;
    }

    // the site's factors of H: for each string on the other sites, the vector of coefficients of X, Y, Z at site l
    static List<(long, long, long)> SiteFactors(Setting s, int l)
    {
        var groups = new Dictionary<PauliString, long[]>();
        ulong off = ~(1UL << l);
        foreach (var (t, c) in s.H)
        {
            char letter = t.Letter(l);
            if (letter == 'I') continue;
            var key = new PauliString(t.X & off, t.Z & off);
            if (!groups.TryGetValue(key, out var v)) groups[key] = v = new long[3];
            v["XYZ".IndexOf(letter)] = checked(v["XYZ".IndexOf(letter)] + c);
        }
        return groups.Values.Select(v => (v[0], v[1], v[2])).Where(v => v != (0, 0, 0)).ToList();
    }

    static (long, long, long) Cross((long X, long Y, long Z) a, (long X, long Y, long Z) b)
        => checked((a.Y * b.Z - a.Z * b.Y, a.Z * b.X - a.X * b.Z, a.X * b.Y - a.Y * b.X));

    static long Dot((long X, long Y, long Z) a, (long X, long Y, long Z) b) => checked(a.X * b.X + a.Y * b.Y + a.Z * b.Z);

    // divided by the gcd of its entries, its first nonzero entry positive
    static (long, long, long) Primitive((long X, long Y, long Z) v)
    {
        long g = Gcd(Gcd(Math.Abs(v.X), Math.Abs(v.Y)), Math.Abs(v.Z));
        if (g == 0) return v;
        long sign = (v.X != 0 ? v.X : v.Y != 0 ? v.Y : v.Z) < 0 ? -1 : 1;
        return (sign * v.X / g, sign * v.Y / g, sign * v.Z / g);
    }

    // G = ⊗ m_l·σ expanded in strings (the zero vector is the identity), and [H, G] = 0 exactly: an anticommuting pair
    // of strings t, g contributes t·g - g·t = 2·t·g
    static bool CommutesWithH(Setting s, IReadOnlyList<(long X, long Y, long Z)> colour)
    {
        checked
        {
            var g = new Dictionary<PauliString, long> { [PauliString.Identity] = 1 };
            for (int l = 0; l < s.N; l++)
            {
                var (mx, my, mz) = colour[l];
                if ((mx, my, mz) == (0, 0, 0)) continue;
                var next = new Dictionary<PauliString, long>();
                foreach (var (str, c) in g)
                    foreach (var (bx, bz, m) in new[] { (1UL, 0UL, mx), (1UL, 1UL, my), (0UL, 1UL, mz) })
                        if (m != 0) next[new PauliString(str.X | (bx << l), str.Z | (bz << l))] = c * m;
                g = next;
            }
            var commutator = new Dictionary<PauliString, (long Re, long Im)>();      // long pairs: Gauss's operators are not checked
            foreach (var (t, ct) in s.H)
                foreach (var (str, cg) in g)
                    if (!PauliString.Commute(t, str))
                    {
                        var (p, k) = PauliString.Multiply(t, str);
                        long x = 2 * ct * cg;
                        var (re, im) = k switch { 0 => (x, 0L), 1 => (0L, x), 2 => (-x, 0L), _ => (0L, -x) };
                        var old = commutator.GetValueOrDefault(p);
                        commutator[p] = (old.Re + re, old.Im + im);
                    }
            return commutator.Values.All(v => v == (0, 0));
        }
    }

    static string Describe((long X, long Y, long Z) m)
    {
        if (m == (0, 0, 0)) return "I";
        var parts = new[] { (m.X, "X"), (m.Y, "Y"), (m.Z, "Z") }.Where(p => p.Item1 != 0).ToList();
        if (parts.Count == 1 && parts[0].Item1 == 1) return parts[0].Item2;
        string body = string.Concat(parts.Select((p, i) =>
            (p.Item1 < 0 ? (i == 0 ? "-" : " - ") : (i == 0 ? "" : " + ")) + (Math.Abs(p.Item1) == 1 ? "" : $"{Math.Abs(p.Item1)}") + p.Item2));
        return $"({body})";
    }

    static Decision? ColourReading(Setting s)
    {
        IReadOnlyList<(long X, long Y, long Z)>? colour;
        try { colour = CircleColour(s); }
        catch (OverflowException) { return null; }                    // an axis or factor too large to cross in a long
        if (colour is null) return null;
        long dim = 1L << (2 * s.N);
        long traceTimesFour = s.DissipatorTimesFour.Where(kv => kv.Key.Row == kv.Key.Col).Sum(kv => kv.Value.Re);
        return new Decision(Palindrome.Witnessed,
            $"F158, a colour on the circle: G = {string.Join("⊗", colour.Select(Describe))} commutes with H and anticommutes with every jump, so rho -> G·rho carries L to -L^dagger - c (c = {Fraction(-2 * traceTimesFour, 4 * dim)}; outside the closure)");
    }

    // The colour law (F169, docs/proofs/PROOF_HEISENBERG_COLOURS_OFF_THE_LETTERS.md): H made of Heisenberg bonds
    // J·(XX + YY + ZZ) with J ≠ 0 and of one-site fields, nothing else, on a connected graph, and on every site exactly
    // one jump at a positive rate along an integer axis n·σ. There the palindrome about -c/2 holds exactly when a
    // colour m, perpendicular to every axis, carries every field, and ⊗(m·σ) is then the element; without an
    // admitted colour the spectrum does not pair about -c/2 (F158), so no element of any kind reflects. On a
    // disconnected graph, with a jump string, or for any other setting, a silence. Public so that its yes, which the
    // circle colour usually finds first inside Decide, can be asked on its own.
    public static Decision? ColourLaw(Setting s) => ColourLawRead(s)?.Decision;

    // The colour law's decision and, where it witnesses, its admitted colour m, the element being (m·sigma)^⊗N.
    static (Decision Decision, (long X, long Y, long Z)? Colour)? ColourLawRead(Setting s)
    {
        if (s.StringJumps.Count > 0) return null;
        var axes = new (long X, long Y, long Z)?[s.N];
        foreach (var (site, jump, rate) in s.Jumps)
        {
            if (rate == 0) continue;
            if (rate < 0 || axes[site] is not null || AxisOf(jump) is not { } n) return null;
            axes[site] = n;
        }
        if (axes.Any(a => a is null)) return null;
        var bonds = new Dictionary<(int, int), long[]>();
        var fields = new long[s.N][];
        for (int l = 0; l < s.N; l++) fields[l] = new long[3];
        try
        {
            foreach (var (t, c) in s.H)
            {
                var sites = Enumerable.Range(0, s.N).Where(l => t.Letter(l) != 'I').ToArray();
                if (sites.Length == 1) { fields[sites[0]]["XYZ".IndexOf(t.Letter(sites[0]))] = checked(fields[sites[0]]["XYZ".IndexOf(t.Letter(sites[0]))] + c); continue; }
                if (sites.Length != 2 || t.Letter(sites[0]) != t.Letter(sites[1])) return null;
                var key = (sites[0], sites[1]);
                if (!bonds.TryGetValue(key, out var v)) bonds[key] = v = new long[3];
                v["XYZ".IndexOf(t.Letter(sites[0]))] = checked(v["XYZ".IndexOf(t.Letter(sites[0]))] + c);
            }
            var edges = new List<(int, int)>();
            foreach (var (key, v) in bonds)
            {
                if (v.All(x => x == 0)) continue;
                if (v[0] != v[1] || v[1] != v[2]) return null;
                edges.Add(key);
            }
            var ax = axes.Select(a => a!.Value).ToArray();
            if (!TiltedAxes.ColourLawProven(s.N, edges.ToArray(), ax)) return null;
            var m = TiltedAxes.AdmittedColour(ax, fields.Select(f => (f[0], f[1], f[2])).ToArray());
            if (m is not { } colour)
            {
                string cause = TiltedAxes.ColourDimension(s.N, ax) == 0 ? "the axes span space, so there is no colour"
                    : Enumerable.Range(0, s.N).Any(l => checked(fields[l][0] * ax[l].X + fields[l][1] * ax[l].Y + fields[l][2] * ax[l].Z) != 0) ? "a field has a part along its own site's axis"
                    : "no single colour carries every field";
                return (new Decision(Palindrome.Obstructed, $"F169, the colour law: {cause}; the spectrum does not pair about -c/2 (F158), so no element of any kind reflects"), null);
            }
            long dim = 1L << (2 * s.N);
            long traceTimesFour = s.DissipatorTimesFour.Where(kv => kv.Key.Row == kv.Key.Col).Sum(kv => kv.Value.Re);
            return (new Decision(Palindrome.Witnessed,
                $"F169, the colour law: G = {Describe(colour)}^⊗{s.N} commutes with H and anticommutes with every jump (c = {Fraction(-2 * traceTimesFour, 4 * dim)})"), colour);
        }
        catch (OverflowException) { return null; }
    }

    // The theodolite's yes: a sandwich (site-local, relabelled, in a turned frame or conditioned on unwatched bits)
    // whose letters' binomial system is solvable; a silence decides nothing. The jump strings go with the setting, each
    // jump support adding its own equations (Theodolite's head comment).
    static Decision? TheodoliteReading(Setting s)
    {
        var t = new Theodolite.Setting(s.N, s.H, s.Jumps, s.StringJumps);
        long dim = 1L << (2 * s.N);
        long traceTimesFour = s.DissipatorTimesFour.Where(kv => kv.Key.Row == kv.Key.Col).Sum(kv => kv.Value.Re);
        var relations = new[] { (Theodolite.Relation.Reflection, "-L^dagger - c"), (Theodolite.Relation.Pi, "-L - c") };
        foreach (int way in new[] { 0, 1, 2, 3 })
            foreach (var (rel, form) in relations)
                if ((way switch { 0 => Theodolite.Read(t, rel), 1 => Theodolite.ReadRelabelled(t, rel), 2 => Theodolite.ReadRotated(t, rel), _ => Theodolite.ReadSectors(t, rel) }) is { } r)
                {
                    string kinds = string.Join(" ", r.Kinds.Select(k => $"{Short(k.A)}{Short(k.B)}"));
                    string frame = r.Axes is { } ax ? $"in the frame turning the axes {ax} onto Z, " : "";
                    string where = r.Relabelling is { } p ? $"after the sites are relabelled l -> [{string.Join(", ", p)}], a sandwich"
                                 : r.Controls is { } cs ? $"{frame}a sandwich conditioned on the bits of the unwatched sites [{string.Join(", ", cs)}],"
                                 : $"{frame}a site-local";
                    return new Decision(Palindrome.Witnessed,
                        $"the theodolite: {where} {(r.Transposed ? "A·rho^T·B" : "A·rho·B")} carries L to {form}, kinds [{kinds}] (d diagonal, a anti-diagonal; outside the closure; c = {Fraction(-2 * traceTimesFour, 4 * dim)})");
                }
        return null;
    }

    static char Short(Theodolite.Kind k) => k == Theodolite.Kind.Diagonal ? 'd' : 'a';

    static bool SameMatrix(Gauss[,] a, Gauss[,] b)
    {
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
                if (a[i, j] != b[i, j]) return false;
        return true;
    }

    public Sextant(LetterCube cube) : base(cube) { }

    // left: what the sextant itself produces.
    public override IReadOnlyList<string> Own => new[] { "verdict", "search", "decision", "sectors", "intertwining", "every value" };


    // A setting: n sites, H as Pauli strings with integer coefficients, one-site jumps (site, matrix, integer rate) and
    // jump strings (a Pauli string on two or more sites at an integer rate, rho -> J·rho·J). Its generator is held four
    // times over in the string basis, the Hamiltonian part and the dissipator apart, entries Gaussian integers.
    public sealed class Setting
    {
        public int N { get; }
        public IReadOnlyList<(PauliString Term, long Coefficient)> H { get; }
        public IReadOnlyList<(int Site, Gauss[,] Jump, long Rate)> Jumps { get; }

        // Jumps that are Pauli strings on two or more sites at once, rate·(J·rho·J - rho), as in the theodolite: a string
        // with one letter is moved to Jumps as that letter's matrix, a rate of zero drops the jump, and a negative rate
        // is formal, read like any other, the readers that need a positive one stepping aside. On a string s of the basis
        // the dissipator is -2·rate where J and s anticommute and 0 where they commute, so it is diagonal there.
        public IReadOnlyList<(PauliString Jump, long Rate)> StringJumps { get; }
        public IReadOnlyDictionary<(PauliString Row, PauliString Col), Gauss> HamiltonianTimesFour { get; }
        public IReadOnlyDictionary<(PauliString Row, PauliString Col), Gauss> DissipatorTimesFour { get; }

        // The integer ceiling of a setting, beside EndCount's MaxCoefficient and the MaxCoupling of BlindSeat and
        // GreyRoom. A setting's input sum W is the sum of |coefficient| over the terms of H and of |rate|·|K|² over the
        // jumps K, |K|² the sum of the squared moduli of a jump's entries: its four entries for a one-site jump, and for
        // a jump string on k sites the entries of its matrix on those sites, 2^k of modulus one; W may not pass
        // MaxInputSum. A jump string's entries of four times the dissipator are -8·rate, on the diagonal, at most
        // 2·|rate|·2^k in modulus, so each bound below holds with its share of W. A jump
        // at rate zero adds nothing to W and needs no bound of its own: its entries are multiplied with each other
        // before the rate, and in unchecked long a wrapped product times zero is still zero. What the sextant computes
        // from a setting in unchecked long then stays inside it: every entry of four times the generator is at most 8W
        // in modulus, its trace times four at most 8·4^N·W, and the largest sum Ask forms, -4^N·v̄ + 2·Tr on the
        // diagonal, at most 24·4^N·W, below 2^63 at N = 6 for every W below 2^48/3; the odd traces sum entries reduced
        // modulo a prime and a trace that stays below 8·4^N·W, and the theodolite's site matrices, built from the same
        // integers in a turned frame, stay below 2^9·W, as do the entries of its jump-support equations, sums of the
        // rates of the jump strings on one support times a unit, four times each rate in a turned frame and two sides
        // of one entry; the fifth trace off the triangles is read in BigInteger, and
        // the end count holds its own ceiling, 2^62, above this one. The colour readers multiply inputs with each other
        // in checked arithmetic and step aside where a product would not fit, so inside the ceiling a large setting can
        // fall to a later reader. A wrapped entry is another generator, and the readers answer for it: without the
        // ceiling, the hopping pair with a Z field and Z light on both sites, H at 2^61, reads Witnessed by the
        // reflection rho -> X⊗X·rho, since -8·2^61 wraps to 0 and the Hamiltonian part is gone, where at coefficient 1
        // F158's odd word Tr(H·ZI) is not zero, and a word's trace only scales with H. A false no is as constructible,
        // a wrapped entry reduced modulo a prime, and is not shown. Intertwines multiplies the generator by a sandwich
        // sum's entries, which a setting does not bound.
        public const long MaxInputSum = 1L << 46;

        public Setting(int n, IEnumerable<(PauliString, long)> h, IEnumerable<(int, Gauss[,], long)> jumps)
            : this(n, h, jumps, Array.Empty<(PauliString, long)>()) { }

        public Setting(int n, IEnumerable<(PauliString, long)> h, IEnumerable<(int, Gauss[,], long)> jumps,
            IEnumerable<(PauliString, long)> stringJumps)
        {
            if (n < 1 || n > 6) throw new ArgumentOutOfRangeException(nameof(n), n, "1 to 6 sites (4^n strings)");
            N = n;
            H = h.ToList();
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
                var on = Enumerable.Range(0, n).Where(l => j.Letter(l) != 'I').ToArray();
                if (on.Length == 1) oneSite.Add((on[0], LetterMatrix(j.Letter(on[0])), rate));
                else strings.Add((j, rate));
            }
            Jumps = oneSite;
            StringJumps = strings;
            foreach (var (site, _, _) in Jumps)
                if (site < 0 || site >= n) throw new ArgumentOutOfRangeException(nameof(jumps), site, $"sites run from 0 to {n - 1}");
            var sum = BigInteger.Zero;
            foreach (var (_, c) in H) sum += BigInteger.Abs(c);
            foreach (var (_, jump, rate) in Jumps)
            {
                var square = BigInteger.Zero;
                foreach (var e in jump) square += (BigInteger)e.Re * e.Re + (BigInteger)e.Im * e.Im;
                sum += BigInteger.Abs(rate) * square;
            }
            foreach (var (j, rate) in StringJumps)
                sum += BigInteger.Abs(rate) * (BigInteger.One << BitOperations.PopCount(j.X | j.Z));
            if (sum > MaxInputSum)
                throw new ArgumentOutOfRangeException(null, sum,
                    $"the sum of |coefficient| over the terms of H and of |rate|·|K|² over the jumps K passes {MaxInputSum}");
            var lh = new Dictionary<(PauliString, PauliString), Gauss>();
            foreach (var s in LetterCube.Strings(n))
                foreach (var (t, c) in H)
                    if (LetterCube.CommutatorCoefficient(t, s) is { } r)
                    {
                        // L_H(s) = -i c [T, s] = -i c 2 i^k Target; times four: -8 c i^(k+1) Target
                        Add(lh, (r.Target, s), (-8 * c) * IPower(r.PhasePower + 1));
                    }
            HamiltonianTimesFour = Clean(lh);
            var ld = new Dictionary<(PauliString, PauliString), Gauss>();
            foreach (var group in Jumps.GroupBy(j => j.Site))
            {
                int l = group.Key;
                if (l < 0 || l >= n) throw new ArgumentOutOfRangeException(nameof(jumps), l, "a jump's site lies on the system");
                var t4 = LetterCube.TransferTimesFour(group.Select(j => (j.Jump, j.Rate)));
                foreach (var s in LetterCube.Strings(n))
                {
                    int b = LetterCube.LetterIndex(s, l);
                    for (int a = 0; a < 4; a++)
                        if (!t4[a, b].IsZero) Add(ld, (LetterCube.WithLetter(s, l, a), s), t4[a, b]);
                }
            }
            // a jump string J at rate r: r·(J·s·J - s) = -2r·s where J and s anticommute, 0 where they commute; times four
            foreach (var (j, rate) in StringJumps)
                foreach (var s in LetterCube.Strings(n))
                    if (!PauliString.Commute(j, s)) Add(ld, (s, s), new Gauss(-8 * rate, 0));
            DissipatorTimesFour = Clean(ld);
        }

        // H placed on every window of an open chain
        public static Setting Chain(int n, IEnumerable<(string Template, long Coefficient)> bonds, IEnumerable<(int, Gauss[,], long)> jumps)
        {
            var h = new List<(PauliString, long)>();
            foreach (var (t, c) in bonds)
                foreach (var placed in LetterCube.ChainTerms(new[] { t }, n)) h.Add((placed, c));
            return new Setting(n, h, jumps);
        }

        // the same jump at the same rate on every site
        public static IEnumerable<(int, Gauss[,], long)> OnEverySite(int n, Gauss[,] jump, long rate)
            => Enumerable.Range(0, n).Select(l => (l, jump, rate));
    }

    static Gauss IPower(int k) => (((k % 4) + 4) % 4) switch { 0 => Gauss.One, 1 => Gauss.I, 2 => -Gauss.One, _ => -Gauss.I };

    static void Add(Dictionary<(PauliString, PauliString), Gauss> m, (PauliString, PauliString) key, Gauss v)
        => m[key] = m.TryGetValue(key, out var old) ? old + v : v;

    static Dictionary<(PauliString, PauliString), Gauss> Clean(Dictionary<(PauliString, PauliString), Gauss> m)
        => m.Where(kv => !kv.Value.IsZero).ToDictionary(kv => kv.Key, kv => kv.Value);

    public enum OnHamiltonian { Keeps, Flips, Breaks }
    public enum OnDissipator { Keeps, Reflects, Breaks }

    // The verdict on the full L: a copy (S L S^-1 = L), the reflection of §9 (S L S^-1 = -L^dagger - c, F158's far
    // end), the reflection of F1's Pi (S L S^-1 = -L - c, the shape Pi_Z = R D has), or neither. Both reflections pair
    // the spectrum about -c/2. The verdicts are exclusive by precedence, copy before reflection before Pi-reflection:
    // with no jumps every copy is also a reflection with c = 0, and with a Hermitian L (Pauli jumps, no H) every
    // reflection is also a Pi-reflection, and each is reported once, as the first that holds.
    public enum Verdict { Copy, Reflection, PiReflection, Neither }

    // The two questions of §9, asked of a move. The verdict is read on the full L; the readings on L_H (keeps it, flips
    // it to -L_H, or neither) and on the dissipator (keeps it, reflects it to -D^dagger - c, or neither) annotate it, and
    // agree with it for traceless jumps: a jump with a trace hides part of its dissipator in a commutator (1 + iZ at
    // rate 1 with a field Z is pure Z dephasing), so the parts can break where the whole is kept. c is fixed by the
    // trace, c = -2 Tr(L)/4^n, and the commutator part is traceless.
    public sealed record Reading(string Move, OnHamiltonian OnH, OnDissipator OnD, Verdict Verdict, long MinusTwoTraceTimesFour, long Dim)
    {
        public string C => Verdict is Verdict.Reflection or Verdict.PiReflection || OnD == OnDissipator.Reflects
            ? Fraction(MinusTwoTraceTimesFour, 4 * Dim) : "";
    }

    static string Fraction(long num, long den)
    {
        if (num == 0) return "0";
        long g = Gcd(Math.Abs(num), den);
        return den / g == 1 ? $"{num / g}" : $"{num / g}/{den / g}";
    }

    static long Gcd(long a, long b) { while (b != 0) (a, b) = (b, a % b); return a; }

    static Dictionary<(PauliString, PauliString), Gauss> Conjugate(IReadOnlyDictionary<(PauliString Row, PauliString Col), Gauss> x, LetterCube.Move m)
    {
        var y = new Dictionary<(PauliString, PauliString), Gauss>();
        foreach (var ((row, col), v) in x)
        {
            var (ri, rp) = m.Apply(row);
            var (ci, cp) = m.Apply(col);
            Add(y, (ri, ci), rp * v * cp.Conj);           // the phases are units: the inverse is the conjugate
        }
        return Clean(y);
    }

    static bool SameMatrix(IReadOnlyDictionary<(PauliString, PauliString), Gauss> a, IReadOnlyDictionary<(PauliString, PauliString), Gauss> b)
        => a.Count == b.Count && a.All(kv => b.TryGetValue(kv.Key, out var v) && v == kv.Value);

    public static Reading Ask(Setting sys, LetterCube.Move m)
    {
        if (m.Sites.Length != sys.N) throw new ArgumentException("the move acts on the system's sites", nameof(m));
        long dim = 1L << (2 * sys.N);
        var h = sys.HamiltonianTimesFour;
        var hm = Conjugate(h, m);
        var onH = SameMatrix(hm, h) ? OnHamiltonian.Keeps
                : SameMatrix(hm, h.ToDictionary(kv => kv.Key, kv => -kv.Value)) ? OnHamiltonian.Flips
                : OnHamiltonian.Breaks;
        var d = sys.DissipatorTimesFour;
        var dm = Conjugate(d, m);
        long traceTimesFour = 0;
        foreach (var ((r, c), v) in d) if (r == c) traceTimesFour += v.Re;
        // c = -2 Tr(D)/dim: compare dim (S D S^-1) with -dim D^dagger + 2 Tr(D) 1, everything times four
        var lhs = dm.ToDictionary(kv => kv.Key, kv => dim * kv.Value);
        var rhs = new Dictionary<(PauliString, PauliString), Gauss>();
        foreach (var ((r, c), v) in d) Add(rhs, (c, r), (-dim) * v.Conj);
        foreach (var s in LetterCube.Strings(sys.N)) Add(rhs, (s, s), new Gauss(2 * traceTimesFour, 0));
        var onD = SameMatrix(dm, d) ? OnDissipator.Keeps
                : SameMatrix(lhs, Clean(rhs)) ? OnDissipator.Reflects
                : OnDissipator.Breaks;
        // the verdict on the full L = L_H + D (Tr L_H = 0, so Tr L = Tr D)
        var l = new Dictionary<(PauliString, PauliString), Gauss>();
        foreach (var kv in h) Add(l, kv.Key, kv.Value);
        foreach (var kv in d) Add(l, kv.Key, kv.Value);
        var full = Clean(l);
        var lm = Conjugate(full, m);
        var lmScaled = lm.ToDictionary(kv => kv.Key, kv => dim * kv.Value);
        var dagger = new Dictionary<(PauliString, PauliString), Gauss>();
        var minus = new Dictionary<(PauliString, PauliString), Gauss>();
        foreach (var ((r, c), v) in full)
        {
            Add(dagger, (c, r), (-dim) * v.Conj);
            Add(minus, (r, c), (-dim) * v);
        }
        foreach (var s in LetterCube.Strings(sys.N))
        {
            Add(dagger, (s, s), new Gauss(2 * traceTimesFour, 0));
            Add(minus, (s, s), new Gauss(2 * traceTimesFour, 0));
        }
        var verdict = SameMatrix(lm, full) ? Verdict.Copy
                    : SameMatrix(lmScaled, Clean(dagger)) ? Verdict.Reflection
                    : SameMatrix(lmScaled, Clean(minus)) ? Verdict.PiReflection
                    : Verdict.Neither;
        return new Reading(m.Name, onH, onD, verdict, -2 * traceTimesFour, dim);
    }

    // The sextant's search: every uniform one-site map of the closure, asked both questions; every map whose verdict
    // is not Neither (copies, reflections and Pi-reflections), each once modulo a global phase.
    public static IReadOnlyList<(LetterCube.SiteMove Map, Reading Reading)> Search(Setting sys)
    {
        var found = new List<(LetterCube.SiteMove, Reading)>();
        foreach (var m in LetterCube.Closure())
        {
            var r = Ask(sys, LetterCube.Move.Uniform(m, sys.N, m.Describe()));
            if (r.Verdict != Verdict.Neither) found.Add((m, r));
        }
        return found;
    }

    // ---- the no: the odd centred traces ----
    //
    // A witness proves a palindrome; the search failing proves nothing. The no comes from an invariant every reflecting
    // element would force: if any similarity carries L to -L^dagger - c or to -L - c, the spectrum is symmetric about
    // -c/2, so every odd power of M = L + c/2 has trace zero. One odd trace that is not zero rules out every element,
    // inside the search space or outside it. Computed exactly modulo the two primes of ModP (both 1 mod 4, so i is a
    // number there), on 4 dim M, which has Gaussian-integer entries: a trace that is not zero modulo a prime is not zero.
    // When every odd trace up to the dimension vanishes modulo both primes, the characteristic polynomial is even or odd
    // (Newton's identities), so the spectrum is symmetric about -c/2, read modulo two primes.

    // Tr((4 dim M)^m) modulo p for every odd m up to maxPower, the first that is not zero
    public static (int Power, long Prime)? OddTraceObstruction(Setting s, int maxPower)
    {
        foreach (long p in ModP.Primes)
            foreach (var (m, tr) in CentredTracesModP(s, maxPower, p))
                if (m % 2 == 1 && tr != 0) return (m, p);
        return null;
    }

    // Tr((4 dim M)^m) modulo p for m = 1, 2, ... up to maxPower, one after the other (the powers are built as they are
    // asked for), M = L + c/2 = L - (Tr L / dim) 1
    public static IEnumerable<(int Power, long Trace)> CentredTracesModP(Setting s, int maxPower, long p)
        => CentredTracesModP(s, maxPower, p, null);

    // The same on a block: L restricted to the span of the strings given, each once and each on the setting's sites,
    // which L must keep (an entry of L from one of them to a string outside throws, as does a string given twice or one
    // past the last site; an entry where the Hamiltonian part and the dissipator cancel is no entry),
    // M = L_V - (Tr L_V / dim V) 1 centred at the block's own mean; null is every string.
    public static IEnumerable<(int Power, long Trace)> CentredTracesModP(Setting s, int maxPower, long p, IReadOnlyCollection<PauliString>? block)
    {
        var strings = block?.ToList() ?? LetterCube.Strings(s.N).ToList();
        int dim = strings.Count;
        ulong inside = s.N == 64 ? ulong.MaxValue : (1UL << s.N) - 1;
        var index = new Dictionary<PauliString, int>();
        for (int i = 0; i < dim; i++)
        {
            if (((strings[i].X | strings[i].Z) & ~inside) != 0)
                throw new ArgumentException($"a string of the block reaches past site {s.N - 1}", nameof(block));
            if (!index.TryAdd(strings[i], i)) throw new ArgumentException($"{strings[i].ToString(s.N)} twice in the block", nameof(block));
        }
        long trace4 = 0;
        var full = new Dictionary<(PauliString, PauliString), Gauss>();
        foreach (var kv in s.HamiltonianTimesFour) Add(full, kv.Key, kv.Value);
        foreach (var kv in s.DissipatorTimesFour) Add(full, kv.Key, kv.Value);
        foreach (var ((r, c), v) in full) if (r == c && index.ContainsKey(r)) trace4 += v.Re;
        long root = ModP.SqrtMinusOne(p);
        long G(Gauss g) => ModP.Mod(ModP.Mod(g.Re, p) + ModP.MulMod(ModP.Mod(g.Im, p), root, p), p);
        // the columns of 4 dim M = dim (4L) - (4 Tr L) 1, sparse
        var cols = new List<(int Row, long Value)>[dim];
        for (int j = 0; j < dim; j++) cols[j] = new List<(int, long)>();
        var diag = new long[dim];
        foreach (var ((r, c), v) in full)
        {
            if (v.IsZero || !index.ContainsKey(c)) continue;
            if (!index.ContainsKey(r))
                throw new ArgumentException($"L carries {c.ToString(s.N)} out of the block, to {r.ToString(s.N)}", nameof(block));
            long x = ModP.MulMod(ModP.Mod(dim, p), G(v), p);
            if (r == c) diag[index[r]] = ModP.AddMod(diag[index[r]], x, p);
            else cols[index[c]].Add((index[r], x));
        }
        long shift = ModP.Mod(-trace4, p);
        for (int i = 0; i < dim; i++) cols[i].Add((i, ModP.AddMod(diag[i], shift, p)));
        // P = M^m, dense, advanced by P <- P M column by column
        var P = new long[dim, dim];
        for (int j = 0; j < dim; j++) foreach (var (r, v) in cols[j]) P[r, j] = ModP.AddMod(P[r, j], v, p);
        for (int m = 1; m <= maxPower; m++)
        {
            if (m > 1)
            {
                var next = new long[dim, dim];
                for (int j = 0; j < dim; j++)
                    foreach (var (k, v) in cols[j])
                        for (int i = 0; i < dim; i++)
                            if (P[i, k] != 0) next[i, j] = ModP.AddMod(next[i, j], ModP.MulMod(P[i, k], v, p), p);
                P = next;
            }
            long tr = 0;
            for (int i = 0; i < dim; i++) tr = ModP.AddMod(tr, P[i, i], p);
            yield return (m, tr);
        }
    }

    // ---- the fifth trace read off the triangles (F137) ----
    //
    // Adopted from docs/ANALYTICAL_FORMULAS.md, F137 (typed in the main repo as FluxAreaFifthMomentClaim): under
    // cooling and heating alone, for bonds J(XX + YY) + D(X_aY_b - Y_aX_b) + Delta ZZ on any graph without fields,
    //   Tr((2L + c)^5) = 1920 4^N sum over triangles Im(t_uv t_vw t_wu) det[(1, 1, 1), cool, heat],
    // t_ab = J + iD the amplitude of the hop a -> b, each triangle walked in one direction for both factors: flux
    // times the area of the triangle the three rate points span. It is read off the terms and the rates, with no
    // generator and so at any number of sites a string holds; it answers null wherever the setting leaves that class
    // (a field, a bond that is not of this form, a jump that is not the lowering or the raising matrix; a multiple or
    // a phase of one of them is not recognised either), throws for a term reaching past the last site, and a value
    // that is not zero is an exact no for every element, the odd-trace obstruction without a power of a matrix. A
    // zero decides nothing.
    public static BigInteger? FluxAreaFifth(int n, IEnumerable<(PauliString Term, long Coefficient)> h, IEnumerable<(int Site, Gauss[,] Jump, long Rate)> jumps)
    {
        if (n < 1 || n > PauliString.MaxSites) throw new ArgumentOutOfRangeException(nameof(n), n, $"1 to {PauliString.MaxSites} sites");
        var cool = new BigInteger[n];
        var heat = new BigInteger[n];
        static bool Same(Gauss[,] a, Gauss[,] b)
            => a.GetLength(0) == 2 && a.GetLength(1) == 2 && a[0, 0] == b[0, 0] && a[0, 1] == b[0, 1] && a[1, 0] == b[1, 0] && a[1, 1] == b[1, 1];
        foreach (var (site, jump, rate) in jumps)
        {
            if (site < 0 || site >= n) throw new ArgumentOutOfRangeException(nameof(jumps), site, $"sites run from 0 to {n - 1}");
            if (rate == 0) continue;
            if (Same(jump, LetterCube.Lowering)) cool[site] += rate;
            else if (Same(jump, LetterCube.Raising)) heat[site] += rate;
            else return null;
        }
        ulong inside = n == 64 ? ulong.MaxValue : (1UL << n) - 1;
        var sums = new Dictionary<PauliString, BigInteger>();
        foreach (var (term, c) in h)
        {
            if (((term.X | term.Z) & ~inside) != 0) throw new ArgumentException($"a term of H reaches past site {n - 1}", nameof(h));
            sums[term] = (sums.TryGetValue(term, out var old) ? old : BigInteger.Zero) + c;
        }
        // per pair a < b the coefficients of XX, YY, XY, YX, ZZ
        var pairs = new Dictionary<(int A, int B), BigInteger[]>();
        foreach (var (term, c) in sums)
        {
            if (c.IsZero || term.IsIdentity) continue;
            int a = -1, bSite = -1, support = 0;
            for (int l = 0; l < n; l++)
                if (term.Letter(l) != 'I')
                {
                    if (support == 0) a = l; else bSite = l;
                    support++;
                }
            if (support != 2) return null;
            int slot = (term.Letter(a), term.Letter(bSite)) switch
            {
                ('X', 'X') => 0, ('Y', 'Y') => 1, ('X', 'Y') => 2, ('Y', 'X') => 3, ('Z', 'Z') => 4, _ => -1,
            };
            if (slot < 0) return null;
            if (!pairs.TryGetValue((a, bSite), out var five)) pairs[(a, bSite)] = five = new BigInteger[5];
            five[slot] += c;
        }
        var re = new BigInteger[n, n];
        var im = new BigInteger[n, n];
        foreach (var ((a, bSite), five) in pairs)
        {
            if (five[0] != five[1] || five[2] != -five[3]) return null;
            re[a, bSite] = re[bSite, a] = five[0];
            im[a, bSite] = five[2];
            im[bSite, a] = -five[2];
        }
        var sum = BigInteger.Zero;
        for (int u = 0; u < n; u++)
            for (int v = u + 1; v < n; v++)
            {
                if (re[u, v].IsZero && im[u, v].IsZero) continue;
                for (int w = v + 1; w < n; w++)
                {
                    // Im(t_uv t_vw t_wu)
                    var pr = re[u, v] * re[v, w] - im[u, v] * im[v, w];
                    var pi = re[u, v] * im[v, w] + im[u, v] * re[v, w];
                    var loop = pr * im[w, u] + pi * re[w, u];
                    if (loop.IsZero) continue;
                    var det = (cool[v] * heat[w] - cool[w] * heat[v]) - (cool[u] * heat[w] - cool[w] * heat[u]) + (cool[u] * heat[v] - cool[v] * heat[u]);
                    sum += loop * det;
                }
            }
        return 1920 * BigInteger.Pow(4, n) * sum;
    }

    public enum Palindrome { Witnessed, Obstructed, SymmetricModP, Open }

    // The sextant's answer to "does the spectrum pair about -c/2?" (the class header has the levels): WITNESSED
    // (exact), OBSTRUCTED (exact), SYMMETRIC-MOD-P (evidence: the odd traces vanish modulo two primes, no element of
    // the closure reflects), OPEN (read below the dimension). By default the traces are read up to the dimension when
    // it is at most 256 (N <= 4) and up to 64 beyond, which leaves the answer OPEN there unless a trace obstructs.
    public sealed record Decision(Palindrome Kind, string Detail);

    // colourLaw: false leaves F169 out, for readings that compare F169's own rule against the decision (TiltedAxes'
    // draws), where asking it would make the comparison its own.
    public static Decision Decide(Setting s, int? maxPower = null, bool colourLaw = true)
    {
        if (s.DissipatorTimesFour.Count == 0)
            return new Decision(Palindrome.Witnessed, "no jumps: -L^dagger = L, the identity reflects with c = 0");
        // an exact odd trace that is not zero rules out every element, so nothing below could witness: asked first, and
        // only without jump strings, since F137's class has one-site jumps alone and FluxAreaFifth reads s.Jumps
        if (s.StringJumps.Count == 0 && FluxAreaFifth(s.N, s.H, s.Jumps) is { } fifth && !fifth.IsZero)
            return new Decision(Palindrome.Obstructed, $"Tr((2L + c)^5) = {fifth}, flux times the area of the rate triangle (F137), exact");
        var witness = Search(s).FirstOrDefault(f => f.Reading.Verdict is Verdict.Reflection or Verdict.PiReflection);
        if (witness.Map is not null)
            return new Decision(Palindrome.Witnessed, $"{witness.Reading.Verdict}: {witness.Map.Describe()} (c = {witness.Reading.C})");
        if (EndCountReading(s) is { } ended)
            return ended;
        if (ColourReading(s) is { } coloured)
            return coloured;
        if (colourLaw && ColourLaw(s) is { } lawful)
            return lawful;
        if (TheodoliteReading(s) is { } read)
            return read;
        int dim = 1 << (2 * s.N);
        int upTo = maxPower ?? (dim <= 256 ? dim : 64);
        var obstruction = OddTraceObstruction(s, upTo);
        if (obstruction is { } o)
            return new Decision(Palindrome.Obstructed, $"Tr(M^{o.Power}) is not zero modulo {o.Prime}");
        return upTo >= dim
            ? new Decision(Palindrome.SymmetricModP, $"every odd trace up to m = {dim} vanishes modulo two primes (evidence, not proof); no element of the closure reflects")
            : new Decision(Palindrome.Open, $"no odd trace up to m = {upTo} obstructs, below the dimension {dim}; no element of the closure reflects");
    }

    // ---- the sectors: a shift that is one number on each sector ----
    //
    // The decision asks whether the whole spectrum pairs about one centre. Beside it the sextant reads sectors: an
    // element S carrying L to -L^dagger - C or to -L - C, with C diagonal in the string basis and not one number, where
    // L keeps every level set of C (no entry of L joins two strings at which C differs) and S keeps every one. The
    // relation then holds on each block of L by itself, and the spectrum of L on each level set, a sector, pairs about
    // its own centre -c/2, c the value of C there; exactly, in Gaussian integers, the generator times four as
    // everywhere here. C needs no check of being real: L is real in the string basis and S is monomial with unit
    // phases, so the diagonal of S L S^-1 is the diagonal of L permuted, and C at the image of a string is minus L's
    // diagonal there and at the string, two heights added. The case it was built for is the sodium nucleus: where ZZ
    // commutes with H, left multiplication by ZZ copies the jump ZZ, which commutes with it, and reflects the four jumps
    // that anticommute with it, so the strings commuting with ZZ and those anticommuting with it pair about two centres
    // 3J0 apart (F167 in docs/ANALYTICAL_FORMULAS.md; experiments/nmr/THE_SODIUM_NUCLEUS_TWO_MIRRORS.md, The two mirrors for
    // the centres and, under Why spin 3/2, One map for both mirrors for the map S(X) = Gamma0·X^T, which reads the same
    // sectors as -L - C where H is real and commutes with ZZ; experiments/nmr/THE_SODIUM_CHAIN.md, its lemma and its ladder,
    // for a jump that commutes with the element kept and one that anticommutes reflected, written there for S and a
    // real H). The theodolite reads S's form between a setting and its twin with every kept jump's rate reversed
    // (Theodolite.ReadBetween, at two nuclei in TheodoliteTests).
    //
    // Two routes offer S: left multiplication by every Pauli string that commutes with every term of H (its terms
    // collected, so a zero term asks nothing; the left-hand twin of One Square §9's corner shift, rho -> rho·F there,
    // asked of the jumps one by one; F158 §(f11), docs/proofs/PROOF_PALINDROME_TWO_END_COUNT.md, takes that row to a
    // far element with a kernel and a part pairing about -sigma, and its record names F167's hulls as parts no far
    // element reaches: at two nuclei under the Ising coupling this reading reads the ladder's rungs through ZZZZ), and
    // every uniform map of the one-site closure, as the search asks them. The first
    // route is limited to the strings that commute with H as the setting writes it, and every candidate of either is
    // checked exactly; a jump with a trace hides part of the Hamiltonian in its dissipator (the note at Reading), and a
    // string that commutes only with the Hamiltonian L carries is not asked. A reading is kept only where one of its
    // sectors says something, more than two strings and off its centre line. Where
    // L + L^dagger = -c on a sector, every eigenvalue there lies on the line Re lambda = -c/2 and pairs about -c/2 of
    // itself: the centre line (experiments/spectral/THE_CENTRE_LINE_ACROSS_THE_LIGHT.md; with Pauli-string jumps such a sector is a
    // grey room of docs/THE_GREY_GLASS.md, F171 and MirrorWorld's GreyRoom, F153's boundary blocks among them), another
    // object, and with Pauli-string jumps the identity reads every sector so wherever H keeps the levels of the
    // dissipator; and a sector of one or two strings pairs about its mean whatever the element, its eigenvalues summing
    // to its trace. The rule reads sectors, not the blocks L splits them into: a sector made of copies of one small block,
    // such as a qubit's beside an idle site, is kept and says no more than that block; which sectors say something is
    // not settled here. Of the readings left, the one with the fewest sectors is kept, the first met among those (the
    // strings in their order, then the closure). It is one reading among those that can exist: without a Hamiltonian
    // the sodium nucleus has one for each of its five jumps. A shift that is one number is the decision's verdict, not
    // a reading here; a silence reads nothing and rules nothing out, and this reading never enters Decide. The sectors
    // are named by Pauli strings: C is its mean plus a sum over the other strings Q of its Walsh support of
    // a_Q·(-1)^<Q,s>, <Q,s> = 0 where Q and s commute, so a sector is a set of patterns of commuting and
    // anticommuting with a basis of that support's span, chosen shortest first and in the strings' order; with more
    // than three basis strings only the sizes are given.
    //
    // Words, fenced: a sector here is a level set of C, not the theodolite's ReadSectors (the bits of unwatched sites)
    // or its sector reading, EndCount's charge sectors and sector connections, Block's joint-popcount sectors,
    // PauliMode's sector of disagreement count k or the sodium chain's sign patterns; a centre is the point -c/2 a
    // sector pairs about, not Atmosphere's centres (the blocks of a correlated price), the letter cube's centre point
    // or BlindSeat's centre seat, and the centre line is the line Re lambda = -c/2, not the cube's centre line of One
    // Square §9.

    public sealed record Sector(IReadOnlyList<PauliString> Strings, long CTimesFour, string Words)
    {
        public string Centre => Fraction(-CTimesFour, 8);
    }

    public sealed record SectorReading(string Element, Verdict Verdict, IReadOnlyList<PauliString> Parities, IReadOnlyList<Sector> Sectors)
    {
        public string Detail
        {
            get
            {
                string form = Verdict == Verdict.Reflection ? "-L^dagger - C" : "-L - C";
                var parts = Sectors.Select((x, k) => k == 0
                    ? $"the spectrum of L on the {x.Strings.Count} {(x.Strings.Count == 1 ? "string" : "strings")} {x.Words} pairs about {x.Centre}"
                    : $"on the {x.Strings.Count} {(x.Words.StartsWith("of one") ? "of another" : x.Words)} about {x.Centre}");
                return $"{Element} carries L to {form}, C one number on each sector: {string.Join(", ", parts)}";
            }
        }
    }

    // The generator times four as the sector reading reads it: its entries, those off the diagonal, its diagonal (real,
    // L being real in the string basis), and for every place off the diagonal where L + L^dagger is not zero the column
    // of one entry of L there (L keeps every level, so both of the place's strings lie in that column's level).
    sealed class SectorGenerator
    {
        public readonly List<PauliString> Strings;
        public readonly Dictionary<(PauliString, PauliString), Gauss> Full;
        public readonly List<(PauliString Row, PauliString Col, Gauss Value)> Off = new();
        public readonly Dictionary<PauliString, long> Diagonal = new();
        public readonly List<PauliString> HermitianOff = new();

        public SectorGenerator(Setting s)
        {
            Strings = LetterCube.Strings(s.N).ToList();
            var l = new Dictionary<(PauliString, PauliString), Gauss>();
            foreach (var kv in s.HamiltonianTimesFour) Add(l, kv.Key, kv.Value);
            foreach (var kv in s.DissipatorTimesFour) Add(l, kv.Key, kv.Value);
            Full = Clean(l);
            foreach (var str in Strings) Diagonal[str] = 0;
            foreach (var ((r, c), v) in Full)
            {
                if (r == c) { Diagonal[r] = v.Re; continue; }
                Off.Add((r, c, v));
                if (!(v + (Full.TryGetValue((c, r), out var w) ? w.Conj : Gauss.Zero)).IsZero) HermitianOff.Add(c);
            }
        }
    }

    // The relation by sectors for one move: its form and C times four on every string, or null.
    static (Verdict Verdict, Dictionary<PauliString, long> CTimesFour)? SectorShift(SectorGenerator g, LetterCube.Move m)
    {
        // Off the diagonal each entry of S L S^-1 must cancel the entry of L^dagger, or of L, at its place; S is monomial,
        // so its images sit at distinct places, and both carry as many entries as L, so then nothing is left there. The
        // first entry that does not cancel ends the form.
        Verdict? form = null;
        foreach (var verdict in new[] { Verdict.Reflection, Verdict.PiReflection })
        {
            bool cancels = true;
            foreach (var (r, c, v) in g.Off)
            {
                var (ri, rp) = m.Apply(r);
                var (ci, cp) = m.Apply(c);
                Gauss other = verdict == Verdict.Reflection
                    ? (g.Full.TryGetValue((ci, ri), out var w) ? w.Conj : Gauss.Zero)
                    : (g.Full.TryGetValue((ri, ci), out var u) ? u : Gauss.Zero);
                if (!(rp * v * cp.Conj + other).IsZero) { cancels = false; break; }
            }
            if (cancels) { form = verdict; break; }
        }
        if (form is null) return null;
        // on the diagonal S L S^-1 holds L's diagonal permuted, so C at the image of s is minus the sum of L's diagonal at
        // s and at its image, the same in both forms
        var image = new Dictionary<PauliString, PauliString>();
        foreach (var s in g.Strings) image[s] = m.Apply(s).Image;
        var c4 = new Dictionary<PauliString, long>();
        foreach (var s in g.Strings) c4[image[s]] = -(g.Diagonal[s] + g.Diagonal[image[s]]);
        if (c4.Values.Distinct().Count() < 2) return null;
        if (g.Off.Any(e => c4[e.Row] != c4[e.Col])) return null;
        if (g.Strings.Any(s => c4[image[s]] != c4[s])) return null;
        // a sector that says something: more than two strings, and off its centre line, where L + L^dagger + C is not zero
        // on its block
        var off = g.HermitianOff.Select(s => c4[s]).ToHashSet();
        foreach (var s in g.Strings) if (2 * g.Diagonal[s] + c4[s] != 0) off.Add(c4[s]);
        if (!c4.Values.GroupBy(v => v).Any(x => x.Count() > 2 && off.Contains(x.Key))) return null;
        return (form.Value, c4);
    }

    static LetterCube.Move LeftBy(PauliString g, int n)
    {
        var sites = Enumerable.Range(0, n)
            .Select(l => FromSandwich($"{g.Letter(l)}.rho", LetterMatrix(g.Letter(l)), LetterMatrix('I')))
            .ToArray();
        return new LetterCube.Move($"rho -> {g.ToString(n)}·rho", sites);
    }

    static SectorReading DescribeSectors(string element, Verdict verdict, Dictionary<PauliString, long> c4, IReadOnlyList<PauliString> strings, int n)
    {
        // the Walsh support of C under the commutation characters, and a basis of its span over GF(2)
        var support = strings.Where(q => !q.IsIdentity)
            .Where(q => strings.Aggregate(Int128.Zero, (w, s) => PauliString.Commute(q, s) ? w + c4[s] : w - c4[s]) != 0)
            .OrderBy(q => BitOperations.PopCount(q.X | q.Z))
            .ToList();
        var basis = new List<PauliString>();
        var table = new Dictionary<int, ulong>();
        foreach (var q in support)
        {
            ulong v = q.X | (q.Z << n);
            for (int bit = 2 * n - 1; bit >= 0 && v != 0; bit--)
            {
                if (((v >> bit) & 1) == 0) continue;
                if (table.TryGetValue(bit, out var row)) v ^= row;
                else { table[bit] = v; basis.Add(q); v = 0; }
            }
        }
        int Pattern(PauliString s) => basis.Select((b, i) => PauliString.Commute(b, s) ? 0 : 1 << i).Sum();
        var valueOf = new Dictionary<int, long>();
        foreach (var s in strings)
        {
            int p = Pattern(s);
            if (valueOf.TryGetValue(p, out var v) && v != c4[s])
                throw new InvalidOperationException("C is not a function of the parities of its Walsh support");
            valueOf[p] = c4[s];
        }
        static string And(IReadOnlyList<string> xs) => xs.Count == 1 ? xs[0] : $"{string.Join(", ", xs.Take(xs.Count - 1))} and {xs[^1]}";
        string Words(int p)
        {
            var with = basis.Where((_, i) => ((p >> i) & 1) == 0).Select(b => b.ToString(n)).ToList();
            var against = basis.Where((_, i) => ((p >> i) & 1) == 1).Select(b => b.ToString(n)).ToList();
            if (against.Count == 0) return $"commuting with {And(with)}";
            if (with.Count == 0) return $"anticommuting with {And(against)}";
            return $"commuting with {And(with)} and anticommuting with {And(against)}";
        }
        var sectors = strings.GroupBy(s => c4[s]).OrderBy(g => g.Key).Select(g => new Sector(g.ToList(), g.Key,
            basis.Count <= 3
                ? string.Join(" or ", g.Select(Pattern).Distinct().OrderBy(p => p).Select(Words))
                : "of one sector")).ToList();
        return new SectorReading(element, verdict, basis, sectors);
    }

    // The relation by sectors asked of one move.
    public static SectorReading? AskBySectors(Setting sys, LetterCube.Move m)
    {
        if (m.Sites.Length != sys.N) throw new ArgumentException("the move acts on the system's sites", nameof(m));
        if (m.Sites.Any(site => site.Image.Distinct().Count() != 4))
            throw new ArgumentException("the move sends two letters of a site to one", nameof(m));
        if (m.Sites.Any(site => site.Phase.Any(u => Math.Abs(u.Re) + Math.Abs(u.Im) != 1)))
            throw new ArgumentException("the move's phases are units (1, i, -1, -i)", nameof(m));
        var g = new SectorGenerator(sys);
        return SectorShift(g, m) is { } r ? DescribeSectors(m.Name, r.Verdict, r.CTimesFour, g.Strings, sys.N) : null;
    }

    // The sextant's sectors: both routes, the reading with the fewest sectors, or null.
    public static SectorReading? Sectors(Setting sys)
    {
        var gen = new SectorGenerator(sys);
        var strings = gen.Strings;
        var terms = new Dictionary<PauliString, long>();
        foreach (var (t, c) in sys.H) terms[t] = (terms.TryGetValue(t, out var old) ? old : 0) + c;
        var h = terms.Where(kv => kv.Value != 0 && !kv.Key.IsIdentity).Select(kv => kv.Key).ToList();
        (string Element, Verdict Verdict, Dictionary<PauliString, long> C)? best = null;
        int fewest = int.MaxValue;
        void Keep(string element, LetterCube.Move m)
        {
            if (SectorShift(gen, m) is not { } r) return;
            int count = r.CTimesFour.Values.Distinct().Count();
            if (count < fewest) (best, fewest) = ((element, r.Verdict, r.CTimesFour), count);
        }
        // Two strings that act alike on every jump, with the same commutation with each Pauli-letter jump and jump string
        // and the same letter on the site of any other jump, carry L to one image, so they give one form and one C; and a
        // left multiplication is an involution on the strings, so it keeps every level of the C it gives (C at the image
        // of s is minus L's diagonal at s and at the image, the same at either end). They read alike, the element's name
        // apart, and the first of them in the strings' order is asked for all.
        var asked = new HashSet<string>();
        foreach (var g in strings)
        {
            if (!h.All(t => PauliString.Commute(g, t))) continue;
            var action = new System.Text.StringBuilder();
            foreach (var (site, jump, _) in sys.Jumps)
            {
                char letter = g.Letter(site);
                char? pauli = "XYZ".Cast<char?>().FirstOrDefault(c => SameMatrix(jump, LetterMatrix(c!.Value)));
                action.Append(pauli is { } p ? (letter == 'I' || letter == p ? '+' : '-') : letter);
            }
            foreach (var (j, _) in sys.StringJumps) action.Append(PauliString.Commute(g, j) ? '+' : '-');
            if (asked.Add(action.ToString())) Keep($"rho -> {g.ToString(sys.N)}·rho", LeftBy(g, sys.N));
        }
        foreach (var m in LetterCube.Closure())
            Keep($"the map {m.Describe()} on every site", LetterCube.Move.Uniform(m, sys.N, m.Describe()));
        return best is { } b ? DescribeSectors(b.Element, b.Verdict, b.C, strings, sys.N) : null;
    }

    // ---- the intertwining: a sandwich sum set beside two settings ----
    //
    // The sextant's second image for a map that need not be a similarity. A sandwich sum M (SandwichSum: a sum of
    // sandwiches, the two ladders Phi and S+ of F125 and F142 among them, maps with a kernel and no inverse) is set
    // beside L the way a move is:
    // M·L_from = Λ·M with Λ the generator of a second setting on the same sites (the setting itself, or another, such
    // as the ring with its wrap bond reversed), −Λ† − c or −Λ − c, exactly in Gaussian integers in the string basis,
    // M held times 2^N and the generators times four (the identity is homogeneous in both, so neither scale enters).
    // This is F125's verb, an INTERTWINING, the relation EndCount's IntertwinerRank reads between two representations,
    // where Ask's is a conjugation; the verdicts are the same four with the same precedence, and the parts annotate
    // them as in Ask (the Hamiltonian part kept, M·L_H = L_H'·M, or flipped, M·L_H = −L_H'·M; the dissipator kept or
    // reflected, M·D + D'†·M = −c·M). What differs is c: a similarity fixes c by the trace, a map with a kernel does
    // not, so c is read off the identity itself, on a nonzero entry of M and then checked on every entry, the
    // sextant's own gesture, the angle at which the two images meet; c is real, the shift of a rate, and C is filled as
    // Ask's Reading fills it, for a reflection or for the dissipator's reflection where the whole does not reflect,
    // empty otherwise. A height parity
    // restricts the sources: on the ring the wrap bond's Jordan-Wigner sign follows the particle number, and a string
    // joins a ket and a bra whose particle numbers differ by its height k_Z mod 2 (its X and Y letters are where the
    // two disagree), so the blocks whose two sides see one flux are the strings of even height, F125's "blocks
    // whose two sides share a parity", which PROOF_CODIM1_BY_ADDITIVITY §5 reads on the cube already (the coherence
    // commutes with Z^⊗N: F61's n_XY parity), and the identity is asked on that class alone, both sides
    // computed on those sources (the ladders and a bond keep the height's parity, a field along X or Y does not, and
    // then a source's image reaches the other class, where the comparison still runs; ClassKept says whether L_from
    // and M keep the sources inside the class and L_to keeps M's images there, and where they do not the verdict is the identity on the
    // sources alone, no intertwining of the restricted generators, and transports nothing). The rank is M's on the
    // sources, modulo the two primes of ModP, the larger of the two, a lower bound on the rational rank (a minor
    // nonzero modulo p is nonzero), and the identity is empty where it is zero. A map with a kernel transports a
    // spectrum partially at most (F125's Jordan transport needs M·x₁ ≠ 0), so this reading never enters Decide: it
    // reads which generator a ladder carries a generator onto, not whether a spectrum pairs. Not called "carries"
    // as the relation's name: that word is the palindrome
    // carrier's (EndCount, experiments/mirror/THE_PALINDROME_WITHOUT_A_CARRIER.md) and the moves' on the cube.

    public sealed record Intertwining(string Move, OnHamiltonian OnH, OnDissipator OnD, Verdict Verdict, string C, int? HeightParity, bool ClassKept, int Rank)
    {
        public bool Holds => Verdict != Verdict.Neither;
    }

    static Dictionary<PauliString, List<(PauliString, Gauss)>> ByColumn(IReadOnlyDictionary<(PauliString Row, PauliString Col), Gauss> x, bool byRow)
    {
        var lists = new Dictionary<PauliString, List<(PauliString, Gauss)>>();
        foreach (var ((r, c), v) in x)
        {
            var key = byRow ? r : c;
            if (!lists.TryGetValue(key, out var list)) lists[key] = list = new List<(PauliString, Gauss)>();
            list.Add((byRow ? c : r, v));
        }
        return lists;
    }

    static void AddTo(Dictionary<PauliString, Gauss> v, PauliString key, Gauss x)
    {
        if (x.IsZero) return;
        var sum = v.TryGetValue(key, out var old) ? old + x : x;
        if (sum.IsZero) v.Remove(key); else v[key] = sum;
    }

    static bool SameVector(Dictionary<PauliString, Gauss> a, Dictionary<PauliString, Gauss> b)
        => a.Count == b.Count && a.All(kv => b.TryGetValue(kv.Key, out var v) && v == kv.Value);

    // R = k·M over every source, k one Gaussian rational fixed by the first nonzero entry of M: holds while every
    // entry agrees (m0·R[i] = k_num·M[i]); the ratio is k = Num/M0
    sealed class Proportional
    {
        public bool Holds = true;
        public Gauss? Num, M0;
        public void Add(Dictionary<PauliString, Gauss> r, IReadOnlyDictionary<PauliString, Gauss> m)
        {
            if (!Holds) return;
            foreach (var key in r.Keys.Union(m.Keys))
            {
                var ri = r.GetValueOrDefault(key);
                var mi = m.GetValueOrDefault(key);
                if (M0 is null)
                {
                    if (mi.IsZero) { if (!ri.IsZero) { Holds = false; return; } continue; }
                    M0 = mi; Num = ri;
                }
                if (M0!.Value * ri != Num!.Value * mi) { Holds = false; return; }
            }
        }
        // the real c with k = −4c: c = −k/4 = −Num·conj(M0)/(4·|M0|²); null when k is not real or M is zero
        public string? C
        {
            get
            {
                if (!Holds || M0 is null) return null;
                var numerator = -(Num!.Value * M0.Value.Conj);
                long den = 4 * (M0.Value.Re * M0.Value.Re + M0.Value.Im * M0.Value.Im);
                return numerator.Im == 0 ? Fraction(numerator.Re, den) : null;
            }
        }
    }

    public static Intertwining Intertwines(Setting from, Setting to, SandwichSum m, int? heightParity = null)
    {
        if (to.N != from.N) throw new ArgumentException("the two settings share their sites", nameof(to));
        if (m.N != from.N) throw new ArgumentException("the sandwich sum acts on the setting's sites", nameof(m));
        if (heightParity is not (null or 0 or 1))
            throw new ArgumentOutOfRangeException(nameof(heightParity), heightParity, "0 (the even heights), 1 (the odd heights) or null (every string)");
        var fromH = ByColumn(from.HamiltonianTimesFour, byRow: false);
        var fromD = ByColumn(from.DissipatorTimesFour, byRow: false);
        var toH = ByColumn(to.HamiltonianTimesFour, byRow: false);
        var toD = ByColumn(to.DissipatorTimesFour, byRow: false);
        var toDRows = ByColumn(to.DissipatorTimesFour, byRow: true);
        var images = new Dictionary<PauliString, IReadOnlyDictionary<PauliString, Gauss>>();
        IReadOnlyDictionary<PauliString, Gauss> Image(PauliString s)
        {
            if (!images.TryGetValue(s, out var img)) images[s] = img = m.Apply(s);
            return img;
        }
        Dictionary<PauliString, Gauss> MTimes(Dictionary<PauliString, List<(PauliString, Gauss)>> l, PauliString s)
        {
            var v = new Dictionary<PauliString, Gauss>();                   // M·L[:, s] = Σ_r L[r, s]·M[:, r]
            if (l.TryGetValue(s, out var col))
                foreach (var (r, x) in col)
                    foreach (var (t, w) in Image(r)) AddTo(v, t, x * w);
            return v;
        }
        Dictionary<PauliString, Gauss> TimesM(Dictionary<PauliString, List<(PauliString, Gauss)>> l, PauliString s, bool adjoint)
        {
            var v = new Dictionary<PauliString, Gauss>();                   // L·M[:, s] = Σ_r M[r, s]·L[:, r]; adjoint: conj of row r
            foreach (var (r, w) in Image(s))
                if (l.TryGetValue(r, out var col))
                    foreach (var (t, x) in col) AddTo(v, t, w * (adjoint ? x.Conj : x));
            return v;
        }
        static Dictionary<PauliString, Gauss> Sum(Dictionary<PauliString, Gauss> a, Dictionary<PauliString, Gauss> b, long sign)
        {
            var v = new Dictionary<PauliString, Gauss>(a);
            foreach (var (k, x) in b) AddTo(v, k, sign * x);
            return v;
        }
        bool InClass(PauliString t) => heightParity is null || (BitOperations.PopCount(t.X) & 1) == heightParity;
        var sources = LetterCube.Strings(from.N).Where(InClass).ToList();
        bool classKept = true;
        bool hKeeps = true, hFlips = true, dKeeps = true, copy = true;
        var dReflects = new Proportional();
        var reflection = new Proportional();
        var piReflection = new Proportional();
        bool empty = true;
        foreach (var s in sources)
        {
            var ms = Image(s);
            if (ms.Count > 0) empty = false;
            if (classKept)
            {
                if (fromH.TryGetValue(s, out var ch) && ch.Any(e => !InClass(e.Item1))) classKept = false;
                if (fromD.TryGetValue(s, out var cd) && cd.Any(e => !InClass(e.Item1))) classKept = false;
                foreach (var (r, _) in ms)
                {
                    if (!InClass(r)) { classKept = false; break; }
                    if (toH.TryGetValue(r, out var th) && th.Any(e => !InClass(e.Item1))) { classKept = false; break; }
                    if (toD.TryGetValue(r, out var td) && td.Any(e => !InClass(e.Item1))) { classKept = false; break; }
                }
            }
            var aH = MTimes(fromH, s);
            var aD = MTimes(fromD, s);
            var bH = TimesM(toH, s, adjoint: false);
            var bD = TimesM(toD, s, adjoint: false);
            var bDd = TimesM(toDRows, s, adjoint: true);
            if (hKeeps && !SameVector(aH, bH)) hKeeps = false;
            if (hFlips && !SameVector(aH, Sum(new Dictionary<PauliString, Gauss>(), bH, -1))) hFlips = false;
            if (dKeeps && !SameVector(aD, bD)) dKeeps = false;
            dReflects.Add(Sum(aD, bDd, 1), ms);
            var a = Sum(aH, aD, 1);
            if (copy && !SameVector(a, Sum(bH, bD, 1))) copy = false;
            reflection.Add(Sum(Sum(a, bH, -1), bDd, 1), ms);
            piReflection.Add(Sum(Sum(a, bH, 1), bD, 1), ms);
        }
        var onH = hKeeps ? OnHamiltonian.Keeps : hFlips ? OnHamiltonian.Flips : OnHamiltonian.Breaks;
        var onD = dKeeps ? OnDissipator.Keeps : dReflects.C is not null ? OnDissipator.Reflects : OnDissipator.Breaks;
        var verdict = empty ? Verdict.Neither
                    : copy ? Verdict.Copy
                    : reflection.C is not null ? Verdict.Reflection
                    : piReflection.C is not null ? Verdict.PiReflection
                    : Verdict.Neither;
        string c = verdict switch { Verdict.Reflection => reflection.C!, Verdict.PiReflection => piReflection.C!, _ => onD == OnDissipator.Reflects ? dReflects.C! : "" };
        // the rank of M on the sources, modulo each prime with i a square root of −1 there, the larger of the two
        var index = new Dictionary<PauliString, int>();
        foreach (var s in LetterCube.Strings(from.N)) index[s] = index.Count;
        int rank = 0;
        foreach (long p in ModP.Primes)
        {
            long root = ModP.SqrtMinusOne(p);
            var rows = new List<IReadOnlyDictionary<int, long>>();
            foreach (var s in sources)
            {
                var row = new Dictionary<int, long>();
                foreach (var (t, w) in Image(s))
                {
                    long x = ModP.AddMod(ModP.Mod(w.Re, p), ModP.MulMod(ModP.Mod(w.Im, p), root, p), p);
                    if (x != 0) row[index[t]] = x;
                }
                if (row.Count > 0) rows.Add(row);
            }
            rank = Math.Max(rank, ModP.SparseRank(rows, p));
        }
        return new Intertwining(m.Name, onH, onD, verdict, c, heightParity, classKept, rank);
    }

    // ---- at every value: the inputs whose parts one element carries alone ----
    //
    // The generator is linear in the inputs of a setting line, L = sum over i of x_i·L_i: one input for each Pauli
    // string the BONDS place on the chain, its coefficients summed over the templates that place it, and one for each
    // rate the line types, zero included (each site and kind, each placed jump string); L_i, the part of input i, is
    // the setting with that input at one and every other at zero. An element E that carries L to -L^dagger - c or to -L
    // - c, and carries the part of every input of a set S alone in the same form, carries L at every value of the
    // inputs of S with the others as typed: L there is L plus a real combination of parts of S, and the relation is
    // linear in L with c = -2 Tr(L)/4^N, linear too. This is F1's reading term by term
    // (docs/proofs/MIRROR_SYMMETRY_PROOF.md: each term of H anticommuting with Pi separately, so that no cancellation
    // between terms does the work, each site's dissipator reflected about its own rate) and of a string that commutes
    // with H, which commutes with each term of H separately, the commutator with a string being a sum of distinct
    // strings (docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md, the proof of Theorem 3, step (e)), read for every
    // element the readers find. It reads single inputs: an element can carry a combination of parts and neither alone
    // (the swap class's element carries two fields of one magnitude together), and the line then holds both. Its
    // converse fails: an element that moves with the inputs can pair the spectrum at every value with no one element
    // carrying every part (H = aX + bY under Z light on one site pairs at every a and b not both zero through W = aX +
    // bY, and at a = 2, b = 3 no element read here carries L and X or Y alone), so a set this reading does not name is
    // not decided here. The set of inputs where the spectrum pairs is closed, the odd centred traces being polynomials
    // in the inputs (experiments/mirror/WHICH_BONDS_PAIR_UNDER_COOLING.md: p_k homogeneous of degree k in the couplings and
    // the rates), so an exact no holds on a neighbourhood of the inputs read, of a size not computed here.
    //
    // The elements asked: the identity, every uniform map of the closure in both forms, and where their readers apply
    // the end count's colourings and its certifying far element, the circle colour and the colour law's colour, each
    // checked here exactly and never through Ask's label (with no jumps Ask calls a map that keeps L_H a copy, though
    // it reflects with c = 0); an element of those three readers met twice is asked once. Of those that carry L, the
    // one carrying the most inputs alone is kept, the first met among them, the search ending where one carries them
    // all; its set speaks for that element alone, another element can carry an input it holds, and the free sets of two
    // elements do not combine.
    //
    // Words, fenced: an input is a placed term of the setting line, a rate of one kind on one site or a placed jump
    // string, and its part is the setting of that input alone at one, not a sector, a block or the parts L_H and D that
    // Ask annotates; "at every value" is every real value, zero and negative included, a negative rate being a formal
    // setting.

    public sealed record Input(string Name, long Value, Setting Part);

    // An element as a linear map on the Pauli strings, each string carried to a combination with Gaussian-integer
    // weights, and invertible where that is known: the identity, a move of the cube (every map of the closure is
    // invertible; Of takes a move built by hand on trust), and a left multiplication whose square is a nonzero multiple
    // of the identity.
    public sealed class Element
    {
        public string Name { get; }
        public bool Invertible { get; }
        internal string? Key { get; private init; }              // a left multiplication's W up to a nonzero factor
        readonly Func<PauliString, IReadOnlyList<(PauliString String, GaussBig Weight)>> apply;

        Element(string name, bool invertible, Func<PauliString, IReadOnlyList<(PauliString String, GaussBig Weight)>> apply)
        {
            Name = name;
            Invertible = invertible;
            this.apply = apply;
        }

        public IReadOnlyList<(PauliString String, GaussBig Weight)> Apply(PauliString s) => apply(s);

        public static Element Identity() => new("the identity", true, s => new[] { (s, GaussBig.One) });

        public static Element Of(LetterCube.Move m) => new(m.Name, true, s =>
        {
            var (image, phase) = m.Apply(s);
            return new[] { (image, GaussBig.Of(phase)) };
        });

        // rho -> W·rho, W the integer combination of strings given
        public static Element LeftBy(int n, IReadOnlyList<(string Letters, long Coefficient)> w, string? name = null)
        {
            var terms = new Dictionary<PauliString, BigInteger>();
            foreach (var (letters, c) in w)
            {
                if (letters.Length != n) throw new ArgumentException($"'{letters}' has {letters.Length} letters on {n} sites", nameof(w));
                var p = PauliString.Parse(letters);
                terms[p] = (terms.TryGetValue(p, out var old) ? old : BigInteger.Zero) + c;
            }
            return LeftBy(terms, name ?? $"rho -> {SumOfStrings(w)}·rho");
        }

        internal static Element LeftBy(IReadOnlyDictionary<PauliString, BigInteger> w, string name)
        {
            var terms = w.Where(kv => !kv.Value.IsZero).ToList();
            var square = new Dictionary<PauliString, GaussBig>();
            foreach (var (p, a) in terms)
                foreach (var (q, b) in terms)
                {
                    var (product, k) = PauliString.Multiply(p, q);
                    AddTo(square, product, new GaussBig(a * b, 0) * IPowerBig(k));
                }
            var left = square.Where(kv => !kv.Value.IsZero).ToList();
            bool invertible = left.Count == 1 && left[0].Key == PauliString.Identity;
            var g = terms.Aggregate(BigInteger.Zero, (x, kv) => BigInteger.GreatestCommonDivisor(x, kv.Value));
            if (g.IsZero) g = BigInteger.One;
            int sign = terms.Count > 0 && terms.MinBy(kv => (kv.Key.X, kv.Key.Z)).Value.Sign < 0 ? -1 : 1;
            string key = string.Join(",", terms.OrderBy(kv => (kv.Key.X, kv.Key.Z)).Select(kv => $"{kv.Key.X}.{kv.Key.Z}:{sign * kv.Value / g}"));
            return new(name, invertible, s =>
            {
                var image = new Dictionary<PauliString, GaussBig>();
                foreach (var (p, a) in terms)
                {
                    var (product, k) = PauliString.Multiply(p, s);
                    AddTo(image, product, new GaussBig(a, 0) * IPowerBig(k));
                }
                return image.Where(kv => !kv.Value.IsZero).Select(kv => (kv.Key, kv.Value)).ToList();
            }) { Key = key };
        }
    }

    static GaussBig IPowerBig(int k) => (((k % 4) + 4) % 4) switch
    {
        0 => GaussBig.One,
        1 => new GaussBig(BigInteger.Zero, BigInteger.One),
        2 => new GaussBig(BigInteger.MinusOne, BigInteger.Zero),
        _ => new GaussBig(BigInteger.Zero, BigInteger.MinusOne),
    };

    static void AddTo(Dictionary<PauliString, GaussBig> m, PauliString key, GaussBig v)
        => m[key] = m.TryGetValue(key, out var old) ? old + v : v;

    // A setting's generator times four, exactly, by column and by row, with its trace.
    sealed class Generator
    {
        public readonly int N;
        public readonly Dictionary<(PauliString Row, PauliString Col), GaussBig> Entries;
        public readonly Dictionary<PauliString, List<(PauliString Row, GaussBig Value)>> ByCol = new();
        public readonly Dictionary<PauliString, List<(PauliString Col, GaussBig Value)>> ByRow = new();
        public readonly BigInteger Trace;

        public Generator(Setting s) : this(s.N, Merged(new[] { (BigInteger.One, s) })) { }

        Generator(int n, Dictionary<(PauliString, PauliString), GaussBig> entries)
        {
            N = n;
            Entries = entries.Where(kv => !kv.Value.IsZero).ToDictionary(kv => kv.Key, kv => kv.Value);
            foreach (var ((r, c), v) in Entries)
            {
                if (!ByCol.TryGetValue(c, out var col)) ByCol[c] = col = new();
                col.Add((r, v));
                if (!ByRow.TryGetValue(r, out var row)) ByRow[r] = row = new();
                row.Add((c, v));
                if (r == c) Trace += v.Re;
            }
        }

        // sum over the settings given of a factor times the generator
        public static Generator Sum(int n, IEnumerable<(BigInteger Factor, Setting Part)> parts) => new(n, Merged(parts));

        static Dictionary<(PauliString, PauliString), GaussBig> Merged(IEnumerable<(BigInteger Factor, Setting Part)> parts)
        {
            var m = new Dictionary<(PauliString, PauliString), GaussBig>();
            foreach (var (f, s) in parts)
                foreach (var kv in s.HamiltonianTimesFour.Concat(s.DissipatorTimesFour))
                {
                    var v = new GaussBig(f, 0) * GaussBig.Of(kv.Value);
                    m[kv.Key] = m.TryGetValue(kv.Key, out var old) ? old + v : v;
                }
            return m;
        }

        public bool SameAs(Generator o) => N == o.N && Entries.Count == o.Entries.Count
            && Entries.All(kv => o.Entries.TryGetValue(kv.Key, out var v) && v == kv.Value);
    }

    // Does E carry L to -L^dagger - c (Reflection) or to -L - c (PiReflection), c = -2 Tr(L)/4^N? Exactly, on every
    // string: E·(4L) + F·E + 4c·E = 0 times 4^N, F = (4L)^dagger or 4L. An element not known to be invertible carries
    // nothing.
    public static bool Carries(Setting s, Element e, Verdict form) => Carries(new Generator(s), e, form);

    static bool Carries(Generator g, Element e, Verdict form)
    {
        if (form is not (Verdict.Reflection or Verdict.PiReflection))
            throw new ArgumentOutOfRangeException(nameof(form), form, "a reflection: Reflection or PiReflection");
        if (!e.Invertible) return false;
        var dim = new GaussBig(BigInteger.One << (2 * g.N), BigInteger.Zero);
        var shift = new GaussBig(-2 * g.Trace, BigInteger.Zero);
        foreach (var str in LetterCube.Strings(g.N))
        {
            var acc = new Dictionary<PauliString, GaussBig>();
            if (g.ByCol.TryGetValue(str, out var col))
                foreach (var (r, v) in col)
                    foreach (var (t, x) in e.Apply(r)) AddTo(acc, t, dim * v * x);
            foreach (var (t, x) in e.Apply(str))
            {
                if (form == Verdict.Reflection)
                {
                    if (g.ByRow.TryGetValue(t, out var row))
                        foreach (var (c, v) in row) AddTo(acc, c, dim * v.Conj * x);
                }
                else if (g.ByCol.TryGetValue(t, out var col2))
                    foreach (var (r, v) in col2) AddTo(acc, r, dim * v * x);
                AddTo(acc, t, shift * x);
            }
            if (acc.Values.Any(v => !v.IsZero)) return false;
        }
        return true;
    }

    // The reading: the element kept, its form, the inputs whose parts it carries alone (Free) and the rest (Held), in
    // the order of the inputs; Element null where no element read here carries L.
    public sealed record EveryValueReading(string? Element, Verdict? Form, IReadOnlyList<string> Free, IReadOnlyList<string> Held)
    {
        public string Line
        {
            get
            {
                if (Element is null || Free.Count == 0) return "at other values: not decided here";
                string form = Form == Verdict.Reflection ? "-L^dagger - c" : "-L - c";
                if (Held.Count == 0)
                    return $"at every value: {Element} carries L to {form} and the part of every input on the line alone, so the spectrum pairs at every value of these inputs";
                if (Held.Count < Free.Count)
                    return $"at every value of every input but {Names(Held)}: {Element} carries L to {form} and the part of each other input alone, so the spectrum pairs at every value of those, {Names(Held)} as typed";
                return Free.Count == 1
                    ? $"at every value of {Free[0]}: {Element} carries L to {form} and that input's part alone, so the spectrum pairs at every value of it, every other input as typed"
                    : $"at every value of {Names(Free)}: {Element} carries L to {form} and the part of each of these alone, so the spectrum pairs at every value of these, every other input as typed";
            }
        }

        static string Names(IReadOnlyList<string> names) => names.Count switch
        {
            1 => names[0],
            2 => $"{names[0]} and {names[1]}",
            _ => string.Join(", ", names.Take(names.Count - 1)) + $" and {names[^1]}",
        };
    }

    // The elements the readers find and this reading can apply, each with the forms it is asked in.
    static IEnumerable<(Element Element, Verdict[] Forms)> Candidates(Setting s)
    {
        var both = new[] { Verdict.Reflection, Verdict.PiReflection };
        var reflection = new[] { Verdict.Reflection };
        yield return (Element.Identity(), reflection);
        foreach (var m in LetterCube.Closure())
            yield return (Element.Of(LetterCube.Move.Uniform(m, s.N, $"the map {m.Describe()} on every site")), both);
        if (CountOf(s) is { } count)
        {
            foreach (var g in count.Colourings())
                yield return (Element.LeftBy(s.N, new[] { (g.ToString(s.N), 1L) }, $"rho -> {g.ToString(s.N)}·rho"), reflection);
            if (count.CertifyingFarElement() is { } far)
                yield return (Element.LeftBy(s.N, far.Element, $"rho -> W·rho, W = {SumOfStrings(far.Element)}"), reflection);
        }
        IReadOnlyList<(long X, long Y, long Z)>? circle = null;
        try { circle = CircleColour(s); }
        catch (OverflowException) { }                                  // as ColourReading: too large to cross in a long
        if (circle is not null) yield return (ColourElement(s.N, circle), reflection);
        if (ColourLawRead(s) is { Colour: { } law })
            yield return (ColourElement(s.N, Enumerable.Repeat(law, s.N).ToList()), reflection);
    }

    // rho -> G·rho for G = ⊗ m_l·sigma, expanded in strings (the zero vector is the identity on its site)
    static Element ColourElement(int n, IReadOnlyList<(long X, long Y, long Z)> colour)
    {
        var g = new Dictionary<PauliString, BigInteger> { [PauliString.Identity] = BigInteger.One };
        for (int l = 0; l < n; l++)
        {
            var (mx, my, mz) = colour[l];
            if ((mx, my, mz) == (0, 0, 0)) continue;
            var next = new Dictionary<PauliString, BigInteger>();
            foreach (var (str, c) in g)
                foreach (var (bx, bz, m) in new[] { (1UL, 0UL, mx), (1UL, 1UL, my), (0UL, 1UL, mz) })
                    if (m != 0) next[new PauliString(str.X | (bx << l), str.Z | (bz << l))] = c * m;
            g = next;
        }
        return Element.LeftBy(g, $"rho -> G·rho, G = {string.Join("⊗", colour.Select(Describe))}");
    }

    // The reading at every value of a setting made by its inputs: each input's value times its part summed must give
    // the setting's generator exactly, or the caller has a bug. Asked where the decision witnesses; where no element
    // read here carries L and the part of an input alone, the reading says that nothing is decided.
    public static EveryValueReading EveryValue(Setting s, IReadOnlyList<Input> inputs)
    {
        if (inputs.Any(x => x.Part.N != s.N)) throw new ArgumentException("every part acts on the setting's sites", nameof(inputs));
        var target = new Generator(s);
        if (!target.SameAs(Generator.Sum(s.N, inputs.Select(x => ((BigInteger)x.Value, x.Part)))))
            throw new InvalidOperationException("the inputs do not make the setting: the sum of each value times its part is another generator");
        var parts = inputs.Select(x => new Generator(x.Part)).ToList();
        (Element Element, Verdict Form, List<int> Free)? best = null;
        var seen = new HashSet<string>();
        foreach (var (e, forms) in Candidates(s))
        {
            if (e.Key is { } key && !seen.Add(key)) continue;
            foreach (var form in forms)
            {
                if (!Carries(target, e, form)) continue;
                var free = new List<int>();
                for (int i = 0; i < inputs.Count; i++)
                {
                    if (best is { } leader && free.Count + inputs.Count - i <= leader.Free.Count) break;   // cannot free more
                    if (Carries(parts[i], e, form)) free.Add(i);
                }
                if (best is null || free.Count > best.Value.Free.Count) best = (e, form, free);
            }
            if (best is { } all && all.Free.Count == inputs.Count) break;      // nothing frees more than every input
        }
        if (best is not { } b) return new EveryValueReading(null, null, Array.Empty<string>(), inputs.Select(x => x.Name).ToList());
        var kept = b.Free.ToHashSet();
        return new EveryValueReading(b.Element.Name, b.Form, b.Free.Select(i => inputs[i].Name).ToList(),
            Enumerable.Range(0, inputs.Count).Where(i => !kept.Contains(i)).Select(i => inputs[i].Name).ToList());
    }
}
