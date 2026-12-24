using System.Numerics;
using MirrorWorld;

namespace MirrorWorldTests;

// From-below guard for SparseTable, the elimination the end count ranks and lifts with. Its two answers are fixed
// by the matrix and the prime alone, so each is judged without a second sparse elimination: the rank against ModP.Rank,
// the dense elimination written apart from it (no numbering, no bit map, every step through MulMod), and the relations
// against what defines them, multiplied out in BigInteger, with the independent rows read off the dense ranks of the
// first r rows.
//
// The tables are drawn to reach the places where a word can go wrong: rows that meet so many pivots that one place
// collects more products than a 64-bit sum holds, at the largest word prime in the small tables and at the end count's
// first prime in the large one; residues at the top of the prime; more places filled than the table came with; entries
// that are zero in the field; entries far past the prime.
public class SparseTableTests
{
    // 2, 3 and 65537; the first two primes the end count reads; the largest prime of the word route; and past it the
    // next one, one near 2^61 and the largest a long holds
    const long TopWord = 2147483647, FirstWide = 2147483659;

    static readonly long[] WordPrimes = { 2, 3, 65537, 998244353, 1004535809, TopWord }, WidePrimes = { FirstWide, 2305843009213693951, 9223372036854775783 };

    // rows of a few entries each, about one in three a combination of three rows before it (where the entries are large a
    // sum can wrap past long, and that row is then one like any other)
    static List<long[]> Draw(Random rng, int rows, int cols, Func<long> entry)
    {
        var m = new List<long[]>();
        for (int i = 0; i < rows; i++)
        {
            var row = new long[cols];
            if (i > 3 && rng.Next(3) == 0)
                for (int t = 0; t < 3; t++)
                {
                    int from = rng.Next(i);
                    long by = rng.Next(-3, 4);
                    for (int c = 0; c < cols; c++) row[c] += by * m[from][c];
                }
            else
                for (int t = 0; t < 5; t++) row[rng.Next(cols)] = entry();
            m.Add(row);
        }
        return m;
    }

    static SparseTable Lay(IEnumerable<long[]> rows, Func<int, int>? label = null) => SparseTable.Of(rows.Select(r =>
        (IReadOnlyDictionary<int, long>)Enumerable.Range(0, r.Length).Where(c => r[c] != 0).ToDictionary(c => label is null ? c : label(c), c => r[c])).ToList());

    static IEnumerable<List<long[]>> Tables(int rows, int cols, int each)
    {
        var rng = new Random(20261224);
        foreach (Func<long> entry in new Func<long>[]
                 {
                     () => rng.Next(1, 10) * (rng.Next(2) * 2 - 1),                          // small, both signs
                     () => -rng.Next(1, 4),                                                  // residues p − 1, p − 2, p − 3
                     () => WordPrimes[rng.Next(3, 6)] * rng.Next(0, 3) + rng.Next(-1, 2),    // zero, or next to it, at one of the primes
                     () => rng.NextInt64(-(1L << 60), 1L << 60),                             // far past every word prime
                 })
            for (int t = 0; t < each; t++) yield return Draw(rng, rows, cols, entry);
    }

    [Fact]
    public void The_Rank_Meets_The_Dense_Elimination_In_Words_And_Past_Them()
    {
        int deficient = 0, moved = 0, tables = 0;
        foreach (var m in Tables(90, 64, 3))
        {
            var table = Lay(m);
            var ranks = WordPrimes.Select(p => (P: p, Rank: ModP.Rank(m, p))).ToList();
            foreach (var (p, rank) in ranks)
            {
                Assert.Equal(rank, table.Rank(p));
                Assert.Equal(rank, table.WideRank(p));           // the other route, at a prime both take
                Assert.Equal(rank, ModP.SparseRank(table, p));
            }
            foreach (long p in WidePrimes) Assert.Equal(ModP.Rank(m, p), ModP.SparseRank(table, p));
            tables++;
            if (ranks[^1].Rank < 64) deficient++;
            if (ranks.Where(r => r.P > 3).Select(r => r.Rank).Distinct().Count() > 1) moved++;
        }
        // the anti-vacuity counts: tables short of full rank, and tables whose rank depends on the prime past 2 and 3
        Assert.True(deficient > 0 && deficient < tables, $"{deficient} of {tables} short of full rank");
        Assert.True(moved > 0, "no table's rank moved with the prime");
    }

    // Independent: the rows that raise the rank of the rows before them. Every other row: the one combination with 1 on
    // it, zero past it and zero on the other dependent rows, that gives zero in the field.
    [Fact]
    public void The_Relations_Give_Each_Dependent_Row_From_The_Independent_Rows_Before_It()
    {
        int relations = 0, long3 = 0;
        foreach (var m in Tables(36, 24, 2))
        {
            var table = Lay(m);
            foreach (long p in WordPrimes)
            {
                var (independent, relation) = table.Relations(p);
                var raising = Enumerable.Range(0, m.Count).Where(r => ModP.Rank(m.Take(r + 1).ToList(), p) > (r == 0 ? 0 : ModP.Rank(m.Take(r).ToList(), p))).ToList();
                Assert.Equal(raising, independent);
                Assert.Equal(Enumerable.Range(0, m.Count).Except(raising), relation.Keys);
                foreach (var (r, v) in relation)
                {
                    Assert.Equal(m.Count, v.Length);
                    Assert.Equal(1, v[r]);
                    for (int i = 0; i < v.Length; i++)
                    {
                        Assert.InRange(v[i], 0, p - 1);
                        if (v[i] != 0 && i != r) Assert.True(i < r && raising.Contains(i), $"row {i} stands in the relation of row {r}");
                    }
                    for (int c = 0; c < m[0].Length; c++)
                        Assert.True((Enumerable.Range(0, v.Length).Aggregate(BigInteger.Zero, (a, i) => a + (BigInteger)v[i] * m[i][c]) % p).IsZero, $"mod {p}, row {r}, column {c}");
                    relations++;
                    if (v.Count(x => x != 0) > 3) long3++;
                }
            }
        }
        Assert.True(long3 > 100, $"{long3} of {relations} relations reach more than two other rows");
    }

    // Six entries a row on as many columns as rows: the pivot rows fill up to about seven times the places the table came
    // with, so the store they stand in is outgrown three times and each time taken along.
    [Fact]
    public void Pivot_Rows_That_Outgrow_The_Table_Are_Kept_Whole()
    {
        const int n = 400;
        const long p = 998244353;
        var rng = new Random(20261224);
        var m = Enumerable.Range(0, n).Select(_ =>
        {
            var row = new long[n];
            for (int k = 0; k < 6; k++) row[rng.Next(n)] = rng.Next(1, 1000);
            return row;
        }).ToList();
        var table = Lay(m);
        int rank = ModP.Rank(m, p);
        Assert.True(rank < n, "every row is independent, so no relation is read");
        Assert.Equal(rank, table.Rank(p));
        var (independent, relations) = table.Relations(p);
        Assert.Equal((rank, n - rank), (independent.Count, relations.Count));
        foreach (var (r, v) in relations)
            for (int c = 0; c < n; c++)
                Assert.True((Enumerable.Range(0, n).Aggregate(BigInteger.Zero, (a, i) => a + (BigInteger)v[i] * m[i][c]) % p).IsZero, $"row {r}, column {c}");
    }

    // The columns are numbered afresh inside, so neither the order they stand in, nor their labels, nor columns no row
    // reaches change an answer: the same rows with their columns shuffled into a wider table and with labels far apart,
    // the rank against the dense one, the relations against those of the table as drawn.
    [Fact]
    public void The_Columns_Are_Free_To_Stand_In_Any_Order_And_To_Carry_Any_Label()
    {
        var rng = new Random(20261224);
        int relations = 0;
        foreach (var m in Tables(36, 24, 1))
        {
            var plain = Lay(m);
            var labelled = Lay(m, c => 1_000_000_007 - 97 * c * c);
            int[] seat = Enumerable.Range(0, 64).ToArray();
            rng.Shuffle(seat);
            var start = new int[m.Count + 1];
            for (int i = 0; i < m.Count; i++) start[i + 1] = start[i] + m[i].Count(x => x != 0);
            var shuffled = new SparseTable(64, start, m.SelectMany(r => Enumerable.Range(0, r.Length).Where(c => r[c] != 0).Select(c => seat[c])).ToArray(),
                m.SelectMany(r => r.Where(x => x != 0)).ToArray());
            foreach (long p in WordPrimes)
            {
                int rank = ModP.Rank(m, p);
                var (independent, relation) = plain.Relations(p);
                foreach (var t in new[] { labelled, shuffled })
                {
                    Assert.Equal(rank, t.Rank(p));
                    var other = t.Relations(p);
                    Assert.Equal(independent, other.Independent);
                    Assert.Equal(relation.Keys, other.Relations.Keys);
                    foreach (var (r, v) in relation) Assert.Equal(v, other.Relations[r]);
                }
                relations += relation.Count;
            }
        }
        Assert.True(relations > 100, $"{relations} relations read");
    }

    [Fact]
    public void A_Table_Of_Nothing_Has_Rank_Zero_And_Every_Row_Its_Own_Relation()
    {
        var none = SparseTable.Of(new List<IReadOnlyDictionary<int, long>>());
        var empty = SparseTable.Of(Enumerable.Range(0, 3).Select(_ => (IReadOnlyDictionary<int, long>)new Dictionary<int, long>()).ToList());
        var zeros = new SparseTable(2, new[] { 0, 2, 3 }, new[] { 0, 1, 1 }, new[] { 0L, 7, 14 });     // zero modulo 7
        Assert.Equal((0, 3, 2), (none.Rows, empty.Rows, zeros.Rows));
        foreach (var t in new[] { none, empty, zeros })
        {
            Assert.Equal(0, t.Rank(7));
            Assert.Equal(0, t.WideRank(7));
            var (independent, relations) = t.Relations(7);
            Assert.Empty(independent);
            Assert.Equal(Enumerable.Range(0, t.Rows).Select(r => Enumerable.Range(0, t.Rows).Select(i => i == r ? 1L : 0).ToArray()), relations.OrderBy(kv => kv.Key).Select(kv => kv.Value));
        }
        Assert.Equal(1, zeros.Rank(5));
    }

    [Fact]
    public void The_Word_Route_Refuses_A_Modulus_Past_Its_Word()
    {
        var t = Lay(new[] { new[] { 1L, 2 } });
        Assert.Equal(TopWord, SparseTable.MaxWordPrime);
        foreach (long p in new[] { FirstWide, 1L, 0L, -7L })
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => t.Rank(p));
            Assert.Throws<ArgumentOutOfRangeException>(() => t.Relations(p));
        }
    }
}
