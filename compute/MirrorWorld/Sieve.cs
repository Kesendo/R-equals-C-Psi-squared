namespace MirrorWorld;

using static MirrorWorld.LetterCube;

// The sieve (built 2026-11-10; Tom's word for what it does is narrowing down). A whole family of cells is passed
// through readers that answer for many N at once, the theodolite's every-N reading among them: what it reads holds on
// every open chain (and on the rings its closed traverse names), and the end count is not asked there. Only the rest
// goes to the end count (F158, EndCount), at fixed N, where the cost grows with 2^N. Per cell and geometry (chain, ring) the N
// read are split into the covered ones (a reading holds there: E, S or F below) and the uncovered ones, where the
// stitch at that N or the end count answers; the verdict:
//   Read      a reading (the theodolite's, or the stitch's on what it leaves silent) covers some N read, and every uncovered N read is broken (on the chain the open traverse
//             covers every N, so nothing is asked); or the free chain covers every N from its From on, with no
//             modulus, and every N below it is P or s;
//   Broken    no N read is covered, and every N read is broken (BrokenEveryN: every N from the pass's first is
//             exactly broken, by the end count below the stitch's threshold and by its no, a failing condition (i), (ii)
//             or (iii) of Theorem 2, from there on);
//   Residue   some N read is uncovered, every uncovered N read is palindromic and the free chain's tail does not hold:
//             an element the every-N reading does not see (no product of its site factors, or a relabelling, a
//             turned frame or a longer period, which it leaves out);
//   Mixed     the uncovered N read are palindromic at some N and broken at others;
//   Undecided some uncovered N read is undecided (u: the end count's ranks read its far bound above the near one and
//             decide nothing), and the cell is not Mixed;
//   Law       on the ring, a cell that would be Mixed, a Residue or Undecided, with no tail the stitch's no decides, whose every N from the guard on is decided by a ring law
//             (Stitch.RingLaw: F173's Theorem D, one string per flip set; F173's Corollary E2, one flip shape with a
//             character ratio; F173's Corollary A′, one sign per flip set where every flip set has two sites and a lone excitation hops across each,
//             or a flip shape is solid; Theorems 8, 9 and 10 of the complement connection, the hopping ring, the pairing
//             bond with Z letters beside or between it included, and the pairing bond under a control 1 ± Z·Z of its
//             outer neighbours, its hop and its pairing under the same control or opposite ones), every N below the guard read
//             exactly: decided for every N by the law.
//             Wherever a law exists, every exact letter from its guard on is checked against it, and a disagreement throws.
//             Whatever the verdict, a pass whose law's guard lies within the N read (or one past them) and whose letters
//             below the guard are exact is decided at every N (Pass.DecidedByLaw): a Read ring cell broken at the
//             uncovered N read, such as XY (BEBE), is then decided past them too, its odd rings broken.
// The yes side holds for every N it covers, a BrokenFrom for every N from it on (from the pass's first N for a Broken
// with BrokenEveryN), and a ring law for every N from its guard on, every N from the first being decided where
// DecidedByLaw says so; the rest holds at the N read (p and b only as the end count's rank readings, evidence at most,
// and u not at all)
// and says nothing past them. A silence is not
// a no: the residue is where it isn't, and an element understood there is a reader the sieve can gain. The order is the
// fast no first: the stitch's local no (Stitch.LocalHolonomy, a local check, no solve) is asked before the theodolite's
// reading, which is not asked on a geometry whose every N the local no already decides.
//
// The first census (ClaudeTasks/2026-11-10-everyn-census, private): every cell of one to three of the nine two-letter
// bond terms, signs ±, under Z dephasing, N up to 6. On the chain the reading and the end count split it with nothing
// between. On the ring the residue is XZ ± ZY and YZ ± ZX, with or without ZZ: broken on every chain read and paired on
// every ring read, and for +XZ+ZY the far element is no product (XXX + YYY at three sites). CZ on every ring bond,
// diagonal and so commuting with the dephasing, carries the ring Hamiltonian of XZ ± ZY (± ZZ) onto that of
// ZX ± YZ (± ZZ), so up to the sign of H the two families are one.
//
// Light along one Pauli letter other than Z on every site is turned to Z for the stitch's readers (TurnedToZ, a proper
// rotation of the letters, the spectrum unchanged); the theodolite and the end count read the cell as it is. Every bond
// cell of one or two terms under X or Y light then answers at every N read as its turned cell under Z, with no residue;
// ten of them the theodolite reads only turned, and the sieve reads them through the stitch on the turned cell.
//
// Parent: the theodolite, whose every-N reading is the sieve's first yes; the end count is asked, not inherited.
// Only Pauli-letter jumps (X, Y or Z) at rates of zero or more, since the end count reads Pauli-string jumps; positive
// rates do not enter its kernels, a rate of zero drops the jump, and a negative one is refused where the end count is
// asked.
public sealed class Sieve : GameObject
{
    public Sieve(Theodolite theodolite) : base(theodolite) { }

    // left: what the sieve itself produces.
    public override IReadOnlyList<string> Own => new[] { "sieve", "residue" };

    public enum Verdict { Read, Broken, Residue, Mixed, Law, Undecided }

    // One cell through the sieve on one geometry: the every-N reading (null when silent), and per N read a letter:
    // E covered by the reading (no end count asked), P/B palindromic/broken by the end count exactly, p/b by its ranks,
    // u where its ranks decide nothing (the far bound above the near one), counted neither palindromic nor broken.
    // S: the stitch reads this N, where the theodolite was silent, and its solve at the window reads every N from the
    // window on; s: the stitch's yes at that one N, with no reading at the window (it counts like the end count's P);
    // C: broken by the stitch's no (a condition of Theorem 2 fails), exact, no end count asked. BrokenFrom: the smallest
    // N from which every N is exactly broken (B or C below the stitch's threshold, C from it), null where the stitch
    // gives no every-N no; BrokenEveryN: a Broken whose BrokenFrom is its first N. A Mixed with a BrokenFrom pairs only below it. F: covered by the free chain
    // (Stitch.FreeEveryN), every N from its From on and, on the ring, every N no modulus of it divides; a cell the free
    // chain covers from its From on with no modulus, every N below it P or s, is Read.
    // DecidedByLaw: a ring law exists, its guard lies within the lengths read or one past them, and every letter below
    // the guard is exact, so every N from the first is decided, below the guard by its letter and from the guard on by
    // the law (which every exact letter from the guard on agrees with), whatever the verdict says: a Read cell whose
    // uncovered lengths are broken at the N read is then decided at those lengths past them too, by the law.
    public sealed record Pass(Theodolite.Traverse? Traverse, int From, string Letters, Verdict Verdict, int? BrokenFrom = null,
        Stitch.Free? Free = null, Stitch.RingLawReading? Law = null, bool DecidedByLaw = false)
    {
        public bool BrokenEveryN => Verdict == Verdict.Broken && BrokenFrom == From;
    }

    public sealed record Entry(string Name, Theodolite.Cell Cell, Pass Chain, Pass Ring);

    static readonly Theodolite.Relation[] Pairing = { Theodolite.Relation.Pi, Theodolite.Relation.Reflection };

    // stitch: ask the stitch's readers too (its local no first, its yes where the theodolite leaves N uncovered; one jump
    // letter on every site, turned to Z)
    public static Entry Run(string name, Theodolite.Cell cell, int maxN, bool stitch = true)
    {
        var norm = cell.Normalized();
        JumpLetters(norm.Jumps.Select(j => j.Jump));                                   // Pauli letters only, before any work
        // both geometries start at max(3, span) sites: a cell whose smallest chain and ring pass maxN has no N to read
        // and is refused, not given a verdict over no letters
        int chainFrom = Math.Max(3, norm.Span), ringFrom = norm.SmallestRing;
        if (Math.Min(chainFrom, ringFrom) > maxN)
            throw new ArgumentException($"the cell's smallest chain and ring have {Math.Min(chainFrom, ringFrom)} sites (it spans {norm.Span}), "
                + $"past the largest N asked ({maxN})");
        // the stitch's readers read light along Z; one other letter on every site is turned to Z first (TurnedToZ), the
        // theodolite and the end count reading the cell as it is
        var z = stitch ? TurnedToZ(norm) ?? norm : norm;
        // the fast no first: the stitch's local no (no solve); where it decides every N of a geometry the theodolite is
        // not asked there. Then the theodolite, and the stitch's yes (a solve at its window) only where the theodolite
        // leaves N uncovered.
        var no = stitch ? Stitch.LocalHolonomy(z) : (null, null);
        var (holChain, holRing) = no;
        bool chainDecided = holChain is int hc && hc <= chainFrom;
        bool ringDecided = holRing is int hr && hr <= ringFrom;
        Theodolite.Traverse? open = null, closed = null;
        if (!chainDecided || !ringDecided)
        {
            var equations = new Theodolite.CellEquations(norm);              // one object for up to four readings
            foreach (var rel in Pairing)
            {
                if (!chainDecided) open ??= Theodolite.EveryN(equations, rel);
                if (!ringDecided) closed ??= Theodolite.EveryN(equations, rel, closed: true);
            }
        }
        bool ringCovered = closed?.Closures?.Any(c => c.Modulus == 1) == true;
        Stitch.Reach? sChain = stitch && open is null ? Stitch.EveryN(z, ring: false, no) : null;
        Stitch.Reach? sRing = stitch && !ringCovered ? Stitch.EveryN(z, ring: true, no) : null;
        // the free chain, where the theodolite and the stitch's every-N yes leave N uncovered
        Stitch.Free? fChain = stitch && open is null && sChain?.Bulk is null ? Stitch.FreeEveryN(z, ring: false) : null;
        Stitch.Free? fRing = stitch && !ringCovered && sRing?.Bulk is null ? Stitch.FreeEveryN(z, ring: true) : null;
        var law = stitch ? Stitch.RingLaw(z) : null;
        var chain = Through(open, sChain, fChain, chainFrom, maxN, n => open is not null, norm.Chain, null);
        var ring = Through(closed, sRing, fRing, ringFrom, maxN, n => closed is not null && closed.Closes(n), norm.Ring, law);
        return new Entry(name, cell, chain, ring);
    }

    // Every cell of a family through Run, on every core at once, the entries in the family's order. Two cells read at the
    // same time share only what no reader writes: the jump matrices and the offsets a family lays into several cells, and
    // the constant tables. All the rest, the normalised cell, its equations, the stitch's tables, the settings, the end
    // counts and what each of these remembers, Run builds for its one cell. A cell Run throws on, such as one past maxN or
    // one where a reading meets a no at one N, throws here too, and then no entry comes back.
    public static IReadOnlyList<Entry> RunAll(IEnumerable<(string Name, Theodolite.Cell Cell)> family, int maxN, bool stitch = true)
        => OnEveryCore(family.ToList(), c => Run(c.Name, c.Cell, maxN, stitch)).ToList();

    // f of every item, the answers in the items' order, each handed on as soon as it and all before it are there. The items
    // go out in that order, one at a time to the next free core, since a few cells take far longer than the rest; f runs on
    // several items at once, so whatever it writes must be its own. Nothing is read before the first answer is asked for,
    // and a second enumeration reads all anew. Where f throws, the first in the items' order is thrown when its turn comes,
    // as itself, as a plain loop throws it; from then on, or once the caller stops asking, no further item goes out, and
    // those under way are waited for.
    public static IEnumerable<TAnswer> OnEveryCore<TItem, TAnswer>(IReadOnlyList<TItem> items, Func<TItem, TAnswer> f)
    {
        var answers = items.Select(_ => new TaskCompletionSource<TAnswer>()).ToArray();
        int handed = 0;
        void Work()
        {
            for (int i; (i = Interlocked.Increment(ref handed) - 1) < answers.Length;)
                try { answers[i].SetResult(f(items[i])); }
                catch (Exception ex) { answers[i].SetException(ex); }
        }
        var cores = Enumerable.Range(0, Environment.ProcessorCount).Select(_ => Task.Run(Work)).ToArray();
        try
        {
            foreach (var answer in answers) yield return answer.Task.GetAwaiter().GetResult();
        }
        finally
        {
            Interlocked.Exchange(ref handed, answers.Length);
            Task.WaitAll(cores);
        }
    }

    // The end count's reading at one length as a letter: P or B exactly, p or b by its ranks, u where they decide nothing.
    public static char LetterOf(EndCount.Reading v) =>
        v == EndCount.Reading.Undecided ? 'u'
        : EndCount.IsPalindrome(v) ? (EndCount.IsExact(v) ? 'P' : 'p') : (EndCount.IsExact(v) ? 'B' : 'b');

    // A ring law decides every length where its guard lies within the lengths read or one past them and every letter
    // below the guard is exact (no p, b or u).
    public static bool DecidedBelowGuard(string letters, int from, int guard, int maxN) =>
        guard <= maxN + 1 && Enumerable.Range(from, Math.Max(0, guard - from)).All(n => letters[n - from] is not ('p' or 'b' or 'u'));

    // A Mixed, a Residue or an Undecided cell that a ring law decides at every length, with no "broken for every N from" of
    // the stitch's no, is Law.
    public static Verdict WithLaw(Verdict verdict, bool hasBrokenFrom, bool decidedByLaw) =>
        verdict is Verdict.Mixed or Verdict.Residue or Verdict.Undecided && !hasBrokenFrom && decidedByLaw ? Verdict.Law : verdict;

    // A geometry's verdict from its letters alone and whether the free chain's tail holds (the rules at the head): E, S
    // and F count as covered, s, P and p as palindromic, B, b and C as broken, and u as neither, so a u makes the cell
    // Undecided unless it is Mixed (or the free chain's tail holds, which Through never finds beside a u: the tail needs
    // P or s below its start, and every length from it on reads E, S, s or F).
    public static Verdict Classify(string letters, bool freeTail)
    {
        bool anyCovered = letters.Contains('E') || letters.Contains('S') || letters.Contains('F');
        bool anyPal = letters.Any(c => c is 'P' or 'p' or 's'), anyBroken = letters.Any(c => c is 'B' or 'b' or 'C');
        return freeTail && !anyBroken ? Verdict.Read
            : anyPal && anyBroken ? Verdict.Mixed
            : letters.Contains('u') ? Verdict.Undecided
            : anyPal ? Verdict.Residue
            : anyCovered ? Verdict.Read
            : Verdict.Broken;
    }

    static Pass Through(Theodolite.Traverse? t, Stitch.Reach? st, Stitch.Free? free, int from, int maxN, Func<int, bool> covered,
        Func<int, Theodolite.Setting> build, Stitch.RingLawReading? law)
    {
        var letters = new System.Text.StringBuilder();
        for (int n = from; n <= maxN; n++)
        {
            // a yes and the stitch's no at one N would be a contradiction in the construction, not a finding about the cell
            if ((covered(n) || free?.Reads(n) == true) && st is not null && st.Breaks(n))
                throw new InvalidOperationException($"N = {n}: a reading covers an N the stitch's no breaks");
            if (covered(n)) { letters.Append('E'); continue; }
            if (st is not null && st.Reads(n)) { letters.Append(st.Bulk is not null ? 'S' : 's'); continue; }
            if (free is not null && free.Reads(n)) { letters.Append('F'); continue; }
            if (st is not null && st.Breaks(n)) { letters.Append('C'); continue; }
            var v = Count(build(n)).Verdict();
            letters.Append(LetterOf(v));
        }
        string s = letters.ToString();
        // the free chain covers every N from its From on: the N below it, each read and each P or s, make the cell read
        bool freeTail = free is { Moduli.Count: 0 } && free.From <= maxN + 1
            && Enumerable.Range(from, Math.Max(0, free.From - from)).All(n => n > maxN || s[n - from] is 'P' or 's');
        Verdict verdict = Classify(s, freeTail);
        // broken for every N: from the stitch's threshold on by its no, below it at each N by a letter read here (B or C)
        // or, past maxN, by the stitch's own fixed-N no or Theorem 2 read whole at that N (EndCount.ComplementConnection,
        // exact both ways, up to ten sites)
        bool Gap(int n) => st!.Breaks(n) || n <= 10 && Count(build(n)).ComplementConnection() is { AllGood: false };
        bool Broken(int n) => n <= maxN ? s[n - from] is 'B' or 'C' : Gap(n);
        int? brokenFrom = null;
        if (st?.BreaksFrom is int b)
        {
            int n0 = Math.Max(b, from);
            while (n0 > from && Broken(n0 - 1)) n0--;
            brokenFrom = n0;
        }
        // a ring law checked against every exact letter from its guard on; where it decides a cell left Mixed, a
        // Residue or Undecided that the stitch's no has not decided already (every N below the guard read exactly, none past maxN
        // unread), the cell is decided for every N
        bool decidedByLaw = false;
        if (law is not null)
        {
            for (int n = Math.Max(from, law.Guard); n <= maxN; n++)
            {
                char ch = s[n - from];
                bool? exact = ch is 'P' or 'E' or 'S' or 's' or 'F' ? true : ch is 'B' or 'C' ? false : null;
                if (exact is bool e && e != law.Pairs(n))
                    throw new InvalidOperationException($"N = {n}: the ring law ({law.Text}) and the letter {ch} disagree");
            }
            decidedByLaw = DecidedBelowGuard(s, from, law.Guard, maxN);
            verdict = WithLaw(verdict, brokenFrom is not null, decidedByLaw);
        }
        return new Pass(t, from, s, verdict, brokenFrom, free, law, decidedByLaw);
    }

    // A cell whose every jump is one Pauli letter P other than Z (each jump on every site, so one letter per site),
    // carried by a proper rotation of the letters onto the same cell under light along Z: for P = X the turn X ↔ Z,
    // Y → −Y, for P = Y the turn Y ↔ Z, X → −X, each a rotation by π (determinant +1), so a Clifford that conjugates
    // every string into ± a string and carries the generator of the one onto the generator of the other; the spectrum,
    // and so the palindrome, is the same at every N (Theorem 2 of the complement connection turns its light to Z by a proper
    // rotation too; for Y light a different one, its cyclic X → Y → Z → X, the two differing by a quarter turn about Z). Null when the jumps are not one letter other than Z; the rates are kept.
    public static Theodolite.Cell? TurnedToZ(Theodolite.Cell cell)
    {
        var norm = cell.Normalized();
        if (norm.Jumps.Count == 0) return null;
        string letters = JumpLetters(norm.Jumps.Select(j => j.Jump));
        char p = letters[0];
        if (p == 'Z' || letters.Any(c => c != p)) return null;
        char other = p == 'X' ? 'Y' : 'X';                                            // the letter whose sign turns
        (char, long) Turn(char c) => c == p ? ('Z', 1L) : c == 'Z' ? (p, 1L) : c == other ? (other, -1L) : (c, 1L);
        var z = LetterMatrix('Z');
        var fields = norm.Fields.Select(f => { var (l, sg) = Turn(f.Letter); return (l, sg * f.Coefficient); });
        var windows = norm.Windows.Select(w =>
        {
            var turned = w.Letters.Select(Turn).ToList();
            return (new string(turned.Select(t => t.Item1).ToArray()), w.Offsets, turned.Aggregate(w.Coefficient, (acc, t) => acc * t.Item2));
        });
        return new Theodolite.Cell(norm.Jumps.Select(j => (z, j.Rate)), fields, windows);
    }

    // the end count of a setting, its jumps read off as Pauli strings (each one-site jump must be X, Y or Z), its jump
    // strings as they are; F158's count is blind to the rates only while they are positive, so a rate below zero is
    // refused, and a jump at rate zero is no jump
    public static EndCount Count(Theodolite.Setting s)
    {
        if (s.Jumps.Any(j => j.Rate < 0) || s.StringJumps.Any(j => j.Rate < 0))
            throw new ArgumentException("the end count does not read a negative rate", nameof(s));
        int n = s.N;
        var h = s.H.Select(t => (t.Term.ToString(n), t.Coefficient)).ToList();
        var jumps = s.Jumps.Where(j => j.Rate != 0).Select(j => (j.Site, Letter: JumpLetters(new[] { j.Jump })[0]))
            .Select(j => new string('I', j.Site) + j.Letter + new string('I', n - j.Site - 1))
            .Concat(s.StringJumps.Select(j => j.Jump.ToString(n))).Distinct().ToList();
        return new EndCount(new World(), n, h, jumps);
    }

    static string JumpLetters(IEnumerable<Gauss[,]> jumps)
    {
        var letters = new List<char>();
        foreach (var j in jumps)
        {
            char? hit = "XYZ".Cast<char?>().FirstOrDefault(p => Same(j, LetterMatrix(p!.Value)));
            if (hit is null) throw new ArgumentException("the sieve reads Pauli-letter jumps only (X, Y or Z)");
            letters.Add(hit.Value);
        }
        return new string(letters.ToArray());
    }

    static bool Same(Gauss[,] a, Gauss[,] b)
    {
        for (int i = 0; i < 2; i++)
            for (int k = 0; k < 2; k++)
                if (a[i, k] != b[i, k]) return false;
        return true;
    }

    static readonly string[] BondLetters = { "XX", "XY", "XZ", "YX", "YY", "YZ", "ZX", "ZY", "ZZ" };

    // Every cell of one to maxTerms of the nine two-letter bond terms on (0, 1), the first coefficient +1 and the
    // others ±1, named like "+XZ-ZY", with the jumps jumpLetters at rate 1 on every site.
    public static IEnumerable<(string Name, Theodolite.Cell Cell)> BondFamily(int maxTerms, string jumpLetters)
    {
        var jumps = jumpLetters.Select(j => (LetterMatrix(j), 1L)).ToList();
        for (int size = 1; size <= maxTerms; size++)
            foreach (var combo in Combos(BondLetters.Length, size))
                for (int signs = 0; signs < 1 << (size - 1); signs++)
                {
                    var terms = combo.Select((t, i) => (BondLetters[t], i == 0 || ((signs >> (i - 1)) & 1) == 0 ? 1L : -1L)).ToList();
                    yield return (string.Concat(terms.Select(t => (t.Item2 > 0 ? "+" : "-") + t.Item1)),
                        new Theodolite.Cell(jumps, null, terms.Select(t => (t.Item1, new[] { 0, 1 }, t.Item2))));
                }
    }

    // The bond cells of one to maxTerms terms with every uniform field from {X, Y, Z}, each letter's coefficient 0, +1 or
    // −1 (27 field patterns, the empty one included), named like "+XZ-ZY|+X-Z".
    public static IEnumerable<(string Name, Theodolite.Cell Cell)> FieldFamily(int maxTerms, string jumpLetters)
    {
        var jumps = jumpLetters.Select(j => (LetterMatrix(j), 1L)).ToList();
        foreach (var (name, cell) in BondFamily(maxTerms, jumpLetters))
            for (int code = 0; code < 27; code++)
            {
                var fields = new List<(char, long)>();
                int c = code;
                foreach (char letter in "XYZ")
                {
                    int digit = c % 3;
                    c /= 3;
                    if (digit != 0) fields.Add((letter, digit == 1 ? 1L : -1L));
                }
                string f = string.Concat(fields.Select(x => (x.Item2 > 0 ? "+" : "-") + x.Item1));
                yield return (fields.Count == 0 ? name : $"{name}|{f}", new Theodolite.Cell(jumps, fields, cell.Windows));
            }
    }

    // Every cell of one to maxTerms templates on three sites with letters at both ends (X, Y or Z) and any middle (I, X,
    // Y or Z): 36 templates, the first coefficient +1 and the others ±1, named like "+XZX-YIZ".
    public static IEnumerable<(string Name, Theodolite.Cell Cell)> WindowFamily(int maxTerms, string jumpLetters)
    {
        var jumps = jumpLetters.Select(j => (LetterMatrix(j), 1L)).ToList();
        var templates = (from a in "XYZ" from m in "IXYZ" from b in "XYZ" select $"{a}{m}{b}").ToArray();
        for (int size = 1; size <= maxTerms; size++)
            foreach (var combo in Combos(templates.Length, size))
                for (int signs = 0; signs < 1 << (size - 1); signs++)
                {
                    var terms = combo.Select((t, i) => (templates[t], i == 0 || ((signs >> (i - 1)) & 1) == 0 ? 1L : -1L)).ToList();
                    yield return (string.Concat(terms.Select(t => (t.Item2 > 0 ? "+" : "-") + t.Item1)),
                        new Theodolite.Cell(jumps, null, terms.Select(t => (t.Item1, new[] { 0, 1, 2 }, t.Item2))));
                }
    }

    static IEnumerable<int[]> Combos(int n, int k)
    {
        if (k == 0) { yield return Array.Empty<int>(); yield break; }
        for (int first = 0; first <= n - k; first++)
            foreach (var rest in Combos(n - first - 1, k - 1))
                yield return new[] { first }.Concat(rest.Select(r => r + first + 1)).ToArray();
    }
}
