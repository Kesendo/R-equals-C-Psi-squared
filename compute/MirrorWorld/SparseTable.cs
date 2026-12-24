using System.Buffers;
using System.Numerics;

namespace MirrorWorld;

/// <summary>A sparse integer matrix, laid out once and taken apart modulo as many primes as asked: its rank, and the
/// relations among its rows. Machinery like ModP, not a GameObject.
///
/// Neither answer depends on the order the columns are taken in, and the work does. A row is taken apart from its
/// first column on, by subtracting the pivot row that starts there, and every place of that pivot row the row did not
/// hold is filled. So the columns are numbered by how many rows reach them, the fewest first: a pivot row that starts
/// at a column few rows reach is as a rule subtracted from few, and the crowded columns come last in every row.
/// The rank does not depend on the order of the rows either and takes the shortest first; the relations keep the rows'
/// own order, which says which rows count as the independent ones.
///
/// The residues are 32-bit words, and the row in hand holds one 64-bit sum per place. For a prime below 2^31 a product
/// of two residues stays below 2^62, so a sum kept below 2^63 takes one more product without wrapping, and where that
/// carries it to 2^63 or past it a fixed multiple of p is taken off; the division by p comes only when a place is
/// read. Modulo a larger prime the rank goes through WideRank, the same steps on ModP.MulMod.
///
/// The typed layer ranks the same spans with an elimination of its own, on dictionaries and in the columns' plain
/// order: PalindromeStringSpanWitness.SparseRank in compute/RCPsiSquared.Diagnostics.</summary>
public sealed class SparseTable
{
    /// <summary>The largest modulus of the word route, 2^31 − 1: the product of two residues stays below 2^62.</summary>
    public const long MaxWordPrime = int.MaxValue;

    readonly int width;
    readonly int[] start, column;     // row i holds the places start[i] .. start[i + 1] of column and entry
    readonly long[] entry;
    readonly int[] shortestFirst;     // the rows, by how many places they hold

    public int Rows => start.Length - 1;

    /// <summary>Row i holds entry[k] at column[k] for k from start[i] to start[i + 1] − 1, its columns distinct and
    /// between 0 and width − 1; the entries are of either sign and unreduced. start and entry are kept, not copied.</summary>
    public SparseTable(int width, int[] start, int[] column, long[] entry)
    {
        this.width = width;
        this.start = start;
        this.entry = entry;
        var reached = new int[width];
        foreach (int c in column) reached[c]++;
        var number = new int[width];
        var fewestFirst = ByCount(reached);
        for (int k = 0; k < width; k++) number[fewestFirst[k]] = k;
        this.column = new int[column.Length];
        for (int k = 0; k < column.Length; k++) this.column[k] = number[column[k]];
        var held = new int[Rows];
        for (int i = 0; i < held.Length; i++) held[i] = start[i + 1] - start[i];
        shortestFirst = ByCount(held);
    }

    /// <summary>The table of rows given as maps column -> entry, whatever numbers the columns carry.</summary>
    public static SparseTable Of(IReadOnlyList<IReadOnlyDictionary<int, long>> rows)
    {
        var number = new Dictionary<int, int>();
        var start = new int[rows.Count + 1];
        var column = new List<int>();
        var entry = new List<long>();
        for (int i = 0; i < rows.Count; i++)
        {
            foreach (var (c, x) in rows[i])
            {
                if (!number.TryGetValue(c, out int k)) number[c] = k = number.Count;
                column.Add(k);
                entry.Add(x);
            }
            start[i + 1] = column.Count;
        }
        return new SparseTable(number.Count, start, column.ToArray(), entry.ToArray());
    }

    // the indices in the order of their counts, equal counts in the order they come
    static int[] ByCount(int[] count)
    {
        var next = new int[(count.Length == 0 ? 0 : count.Max()) + 2];
        foreach (int c in count) next[c + 1]++;
        for (int c = 1; c < next.Length; c++) next[c] += next[c - 1];
        var order = new int[count.Length];
        for (int i = 0; i < count.Length; i++) order[next[count[i]]++] = i;
        return order;
    }

    /// <summary>The rank modulo p, for a prime p up to MaxWordPrime; the primality is the caller's
    /// (ModP.SparseRank checks it).</summary>
    public int Rank(long p) => new Elimination(this, Word(p), shortestFirst, record: false).Rank;

    /// <summary>The rows modulo p in their own order, for a prime p up to MaxWordPrime (its primality the caller's): the
    /// rows independent of the rows before them, and for each other row r its relation, the one combination
    /// v with Σ v[i]·row_i = 0, v[r] = 1 and v zero on every other row that is not among the independent ones. Both are
    /// fixed by the matrix and p alone: v reaches only independent rows before r, and those are independent.</summary>
    public (List<int> Independent, Dictionary<int, long[]> Relations) Relations(long p)
    {
        var own = new int[Rows];
        for (int i = 0; i < own.Length; i++) own[i] = i;
        var e = new Elimination(this, Word(p), own, record: true);
        return (e.PivotRows.ToList(), e.Dependent.ToDictionary(r => r, e.Relation));
    }

    static uint Word(long p) => p is > 1 and <= MaxWordPrime ? (uint)p
        : throw new ArgumentOutOfRangeException(nameof(p), p, $"the word route takes a prime up to {MaxWordPrime}");

    /// <summary>One pass over the rows modulo p. A pivot row is kept scaled to a leading 1, which is left out.</summary>
    sealed class Elimination
    {
        readonly uint p;
        readonly ulong off;               // the largest multiple of p not past 2^63
        int[] place;                      // pivot row k holds the places from[k] .. from[k + 1]
        uint[] value;
        int room;                         // how many places both hold
        readonly int[] from;
        readonly int[] pivotRow;          // the row pivot row k came from
        // with the record on: the factor each pivot row was subtracted with, row by row, and the inverse of each
        // pivot's leading residue
        readonly List<(int Pivot, uint Factor)>? taken;
        readonly int[]? takenFrom;
        readonly uint[]? inverse;

        public int Rank { get; }
        public IEnumerable<int> PivotRows => pivotRow.Take(Rank);
        public List<int> Dependent { get; } = new();

        public Elimination(SparseTable t, uint p, int[] order, bool record)
        {
            this.p = p;
            off = (1UL << 63) / p * p;
            int rows = t.Rows;
            from = new int[rows + 1];
            room = Math.Max(16, t.entry.Length);
            place = ArrayPool<int>.Shared.Rent(room);
            value = ArrayPool<uint>.Shared.Rent(room);
            pivotRow = new int[rows];
            if (record) { taken = new(); takenFrom = new int[rows + 1]; inverse = new uint[rows]; }
            var row = new ulong[t.width];                     // the row in hand, each place a sum below 2^63
            var there = new ulong[(t.width + 63) >> 6];       // the places of the row that may hold something
            var startsAt = new int[t.width];                  // 1 + the pivot row that starts at a column, 0 for none
            int rank = 0;
            foreach (int i in order)
            {
                for (int k = t.start[i]; k < t.start[i + 1]; k++)
                {
                    long r = t.entry[k] % p;
                    int c = t.column[k];
                    row[c] = (ulong)(r < 0 ? r + p : r);
                    there[c >> 6] |= 1UL << c;
                }
                bool kept = false;
                for (int b = 0; b < there.Length && !kept; b++)
                    while (there[b] != 0)
                    {
                        int c = (b << 6) + BitOperations.TrailingZeroCount(there[b]);
                        there[b] &= there[b] - 1;
                        uint x = (uint)(row[c] % p);
                        row[c] = 0;
                        if (x == 0) continue;
                        int k = startsAt[c] - 1;
                        if (k < 0) { Keep(row, there, b, x, rank); startsAt[c] = ++rank; pivotRow[rank - 1] = i; kept = true; break; }
                        taken?.Add((k, x));
                        Subtract(row, there, k, x);
                    }
                if (!kept && record) Dependent.Add(i);
                if (record) takenFrom![i + 1] = taken!.Count;
            }
            Rank = rank;
            ArrayPool<int>.Shared.Return(place);
            ArrayPool<uint>.Shared.Return(value);
        }

        // the row less x times pivot row k
        void Subtract(ulong[] row, ulong[] there, int k, uint x)
        {
            ulong f = p - x, m = off;
            var at = place.AsSpan(from[k], from[k + 1] - from[k]);
            var by = value.AsSpan(from[k], at.Length);
            for (int j = 0; j < at.Length; j++)
            {
                int c = at[j];
                ulong z = row[c] + f * by[j];
                row[c] = z - (m & (ulong)((long)z >> 63));     // the multiple of p where z has reached 2^63
                there[c >> 6] |= 1UL << c;
            }
        }

        // the row in hand becomes pivot row k, its leading residue x divided out
        void Keep(ulong[] row, ulong[] there, int b, uint x, int k)
        {
            uint inv = Inverse(x, p);
            if (inverse is not null) inverse[k] = inv;
            int top = from[k];
            for (; b < there.Length; b++)
            {
                ulong m = there[b];
                there[b] = 0;
                for (; m != 0; m &= m - 1)
                {
                    int c = (b << 6) + BitOperations.TrailingZeroCount(m);
                    ulong y = row[c] % p;
                    row[c] = 0;
                    if (y == 0) continue;
                    if (top == room) Grow();
                    place[top] = c;
                    value[top++] = (uint)(y * inv % p);
                }
            }
            from[k + 1] = top;
        }

        void Grow()
        {
            if (room == Array.MaxLength)
                throw new InvalidOperationException($"the pivot rows fill more than {Array.MaxLength} places");
            int held = room;
            room = (int)Math.Min(Array.MaxLength, 2L * room);
            place = Wider(place, held, room);
            value = Wider(value, held, room);
        }

        static T[] Wider<T>(T[] full, int held, int room)
        {
            var wide = ArrayPool<T>.Shared.Rent(room);
            Array.Copy(full, wide, held);
            ArrayPool<T>.Shared.Return(full);
            return wide;
        }

        // the inverse of x modulo the prime m, by Euclid: s·x ≡ a and t·x ≡ b (mod m) all along, and a ends at 1
        static uint Inverse(uint x, uint m)
        {
            long a = m, b = x, s = 0, t = 1;
            while (b != 0)
            {
                long q = a / b;
                (a, b) = (b, a - q * b);
                (s, t) = (t, s - q * t);
            }
            return (uint)(s < 0 ? s + m : s);
        }

        // row r is Σ_k t_k·(pivot row k), and pivot row k is its own row less what was taken from it, times the
        // inverse of its leading residue; the last pivot row first, each t_k then moves to the rows themselves
        public long[] Relation(int r)
        {
            var t = new uint[Rank];
            foreach (var (k, x) in Taken(r)) t[k] = x;
            var v = new long[from.Length - 1];
            v[r] = 1;
            for (int k = Rank - 1; k >= 0; k--)
            {
                if (t[k] == 0) continue;
                uint w = p - (uint)((ulong)t[k] * inverse![k] % p);
                v[pivotRow[k]] = w;
                foreach (var (j, x) in Taken(pivotRow[k])) t[j] = (uint)((t[j] + (ulong)w * x) % p);
            }
            return v;
        }

        ReadOnlySpan<(int Pivot, uint Factor)> Taken(int row)
            => System.Runtime.InteropServices.CollectionsMarshal.AsSpan(taken).Slice(takenFrom![row], takenFrom[row + 1] - takenFrom[row]);
    }

    /// <summary>The rank modulo any prime, through ModP.MulMod: the route past MaxWordPrime, on the same columns.</summary>
    public int WideRank(long p)
    {
        var pivots = new Dictionary<int, (int[] Cols, long[] Vals)>();
        var work = new SortedDictionary<int, long>();
        foreach (int i in shortestFirst)
        {
            work.Clear();
            for (int k = start[i]; k < start[i + 1]; k++)
            {
                long r = ModP.Mod(entry[k], p);
                if (r != 0) work[column[k]] = r;
            }
            while (work.Count > 0)
            {
                int c = work.Keys.First();
                long v = work[c];
                if (!pivots.TryGetValue(c, out var piv))
                {
                    long inv = ModP.ModInverse(v, p);
                    var cols = new int[work.Count];
                    var vals = new long[work.Count];
                    int j = 0;
                    foreach (var (cc, vv) in work) { cols[j] = cc; vals[j] = ModP.MulMod(vv, inv, p); j++; }
                    pivots[c] = (cols, vals);
                    break;
                }
                for (int j = 0; j < piv.Cols.Length; j++)
                {
                    int cc = piv.Cols[j];
                    long nv = ModP.Mod((work.TryGetValue(cc, out long old) ? old : 0) - ModP.MulMod(v, piv.Vals[j], p), p);
                    if (nv == 0) work.Remove(cc); else work[cc] = nv;
                }
            }
        }
        return pivots.Count;
    }
}
