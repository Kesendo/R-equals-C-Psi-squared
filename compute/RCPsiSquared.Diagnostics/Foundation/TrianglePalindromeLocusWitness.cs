using System.Globalization;
using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Numerics;
using RCPsiSquared.Core.Symmetry;

namespace RCPsiSquared.Diagnostics.Foundation;

/// <summary>The triangle's palindromic locus at N = 3, live (claim <see cref="OneDephasedSeatClaim"/>,
/// sections "The triangle's palindromic locus at N = 3", "The triangle with planar fields", "The triangle with a
/// planar field on d" and "The triangle with fields off the plane", and the paragraph "The sheet and blindness, at N = 3 and N = 4" of the section on blind dephased seats, of
/// <c>docs/proofs/PROOF_ONE_DEPHASED_SEAT.md</c>). Heisenberg triangle on (d, u, v) = (0, 1, 2) with
/// couplings J_du, J_dv, J_uv (at most one zero), the jump Z on d alone. Three settings, four pairing rules, and on the planar one the sheet rule.
///
/// <para><b>Letter fields</b>, a single-letter field h_l·σ_{w_l} on every site. A row pairs exactly when it lies in</para>
/// <code>
///     A  a colouring: every nonzero field along one letter p in {X, Y};
///     B  J_du = J_dv and a pi rotation about an axis n ⊥ z with R_n f_d = f_d, R_n f_u = f_v;
///     C  e₂ = J_duJ_dv + J_duJ_uv + J_dvJ_uv = 0, f_d = 0, f_u and f_v ⊥ z, |f_u| = |f_v|.
/// </code>
///
/// <para><b>Planar fields</b>, no field on d and fields f_u, f_v of any direction perpendicular to z. A row pairs
/// exactly when it lies in</para>
/// <code>
///     A  f_u ∥ f_v (one of them zero included);
///     B  J_du = J_dv and |f_u| = |f_v|;
///     C  e₂ = 0 and |f_u| = |f_v|, at any angle;
///     E  R1 = J_uv(J_du − J_dv)² − J_duJ_dv(J_du + J_dv) = 0, R2 = f_u·f_v + 2e₂ = 0,
///        R3 = (J_du + J_uv)|f_u|² + (J_dv + J_uv)|f_v|² + 2(J_du + J_dv + J_uv)(f_u·f_v) = 0.
/// </code>
///
/// <para><b>A road of its own.</b> The proofs are a Python elimination with a stored certificate
/// (<c>simulations/n3_palindrome_covering.py</c>, letter fields), a symbolic sympy derivation
/// (<c>simulations/mirror/n3_planar_field_locus_gate.py</c>, planar fields) and two hand derivations with exact gates
/// (<c>simulations/triangle_field_on_d_gate.py</c>, a planar field on d; <c>simulations/triangle_z_part_gate.py</c>,
/// fields off the plane). This witness shares none of them: it builds the two
/// ends of F158 itself, as the real kernels of W ↦ [H, W] on the Pauli strings whose d-letter is in {I, Z} (near)
/// or {X, Y} (far), with <see cref="BigRational"/> entries and an exact nullspace, and evaluates the classes on the
/// point. A field with two components is two Pauli terms on its site, so the same kernels read both settings. It
/// recomputes the rule at the row asked for and on fixed grids: special loci over all 27 letter words,
/// rows with a field on d (<see cref="FieldOnDGrid"/>), and planar rows on the swap, reciprocal and R1 couplings with parallel, equal-length, generic and E fields and their
/// perturbations, and a row with R2 = R3 = 0 but R1 ≠ 0 that must break. Rational rows of E with J_uv ≠ 0 are scarce;
/// the grid knows one, w = 1, ξ = 8 in the proof's chart, J = (1, 2, 6), and carries E through that row's images under the mirror η₂ → −η₂, a rational turn about z, the swap u ↔ v and a common scale, and
/// through the rows of its corner J_uv = 0, f_u·f_v = 2J_du², which are rational at every rational κ. It is
/// evidence that the rules hold where they read, not the exhaustion, which stays the certificate's and the
/// derivation's.</para>
///
/// <para><b>A field on d.</b> The planar setting also takes a field f_d ≠ 0 perpendicular to z on d, and fields f_u,
/// f_v perpendicular to z of any size, zero included. The kernels read it as they read every field, two Pauli terms on
/// its site. A far element exists exactly in</para>
/// <code>
///     A  f_u and f_v on the line of f_d (each parallel or antiparallel to it, or zero);
///     B  J_du = J_dv and the pi rotation about f_d's axis carries f_u onto f_v (B with its axis along f_d);
///     S  J_du = J_dv and f_u = f_v (the singlet of u and v: a far element, singular; off A the row does not pair);
///     D  J_du = 0, f_u ⊥ f_d, f_d + f_u + f_v = 0, or the same with u and v exchanged (d at an end of a path),
/// </code>
/// <para>and the row pairs exactly in A, B and D. The class reported is the first that holds, in the order A, B, D, S,
/// and a row agrees with the rule when it pairs if and only if it lies in A, B or D, and has a far element if and only
/// if it lies in one of the four.</para>
///
/// <para><b>Fields off the plane.</b> Fields given as (x, y, z), a z part on some site. A z part on d breaks every row
/// (Tr(H·Z_d) = 8·f_d^z, an odd word of F158 §(f5)). With f_d perpendicular to z or zero and a z part on u or v a row
/// pairs exactly in</para>
/// <code>
///     B  J_du = J_dv and the pi rotation about some axis n ⊥ z carries f_u onto f_v (so the z parts q_u, q_v are opposite), n along f_d when
///        f_d ≠ 0 (with f_d = 0 such an n exists exactly when the planar parts have one length and the z parts are opposite),
/// </code>
/// <para>and with f_d ≠ 0 and J_du = J_dv a far element exists exactly in B and in S (f_u = f_v, singular). A row
/// agrees when it pairs if and only if it lies in B, and, where that far end is decided (f_d ≠ 0 perpendicular to z,
/// J_du = J_dv), has a far element if and only if it lies in B or S. With f_d perpendicular to z or zero, the far
/// elements without pairing elsewhere, all with no field on d (S, J_dv = −J_du with f_v = −f_u, some rows with every
/// field along z), are measured, not ruled; rows with a z part on d can hold far elements too, and none pairs.</para>
///
/// <para><b>The far element's locality.</b> Where the row pairs through a one-dimensional far end the witness keeps
/// its element W and reads its operator Schmidt ranks across d | uv, u | dv and v | du (<see cref="OperatorSchmidtRank"/>).
/// A mirror, M·L·M⁻¹ = −L − 2σ or the reflection onto −L† − 2σ (the jump is Hermitian, so ker(L† + 2σ) = ker(L + 2σ)),
/// sends ker L onto that far end, so it sends the identity to a multiple of W, and across every cut its own Schmidt
/// rank is at least W's. A mirror that factorises over the sites, linear or antilinear, after a frame change per site,
/// a transposition or a relabelling of the sites by conjugation, sends the identity to a product. So where W is not a
/// product no such mirror carries the row: the lemma of F116 §4 and, in rank form, of finding 1 of
/// <c>experiments/mirror/THE_CUBE_SITE_BY_SITE.md</c>. A mirror conditioned on the bits of a site is not covered (it sends
/// the identity to a sum over sectors), and a one-sided multiplication by a site permutation, such as B's
/// SWAP_uv·(m·σ)^⊗3, is not a relabelling.</para>
///
/// <para><b>The sheet and blindness.</b> The paragraph of that name in the proof's section on blind dephased seats, on
/// this witness's own route: the blind dimension of d as 3 minus the Krylov rank of the signed Laplacian (not the factor
/// (J_du − J_dv)·e₂ the proof reads it by), the far end restricted to the strings of odd and of even height (k_Z, the
/// number of letters X or Y), and the rule in the setting of the paragraph's first two bullets (fields on u and v
/// nonzero, neither parallel nor antiparallel): with no field on d a far element of odd height exists exactly when d
/// is blind and |f_u| = |f_v|, with a planar field on d exactly on B with f_d on the line of f_u + f_v. The closed form
/// is built at equal lengths, where it exists and is rational, and read against the far end (in it, spanning it where it is
/// one-dimensional, W² a positive multiple of 1, rank two across d | uv on C off B and one on B). The rule is read at
/// the row asked for and on the sheet grid, with a planted mutation per condition in the tests; the symbolic derivation and the
/// N = 4 widening stay with <c>simulations/blind_seat_sheet_gate.py</c>.</para>
///
/// <para>Args: <c>--word</c> (three letters X/Y/Z, one per site d, u, v; default ZXY), <c>--J</c> (J_du,J_dv,J_uv,
/// integers or p/q; default 3,6,-2), <c>--h</c> (h_d,h_u,h_v; default 0,1,1); or, for vector fields, <c>--fu</c> and
/// <c>--fv</c> (x,y or x,y,z each, integers or p/q) with <c>--J</c>, optionally <c>--fd</c> (x,y or x,y,z) for a field on
/// d, and no <c>--word</c> or <c>--h</c>; with every z part zero the planar rules read the row, with one nonzero the rule
/// off the plane.</para></summary>
public sealed class TrianglePalindromeLocusWitness : IInspectable
{
    private readonly string _word;
    private readonly BigRational[] _j, _h;
    private readonly BigRational[]? _fu, _fv, _fd;
    private readonly BigRational _zu = BigRational.Zero, _zv = BigRational.Zero, _zd = BigRational.Zero;
    private bool OffPlane => !_zu.IsZero || !_zv.IsZero || !_zd.IsZero;

    public TrianglePalindromeLocusWitness(string? word = null, string? couplings = null, string? fields = null,
        string? fieldU = null, string? fieldV = null, string? fieldD = null)
    {
        _j = ParseTuple(couplings ?? "3,6,-2", "J", 3);
        if (_j.Count(x => x.IsZero) > 1)
            throw new ArgumentException("--J leaves the triangle disconnected (two couplings zero); the locus is stated for connected rows.");
        if (fieldU is not null || fieldV is not null || fieldD is not null)
        {
            if (word is not null || fields is not null)
                throw new ArgumentException("--fu/--fv/--fd read vector fields (x,y or x,y,z); " +
                                            "--word/--h the letter setting. Give one of the two.");
            (_fu, _zu) = ParseField(fieldU ?? "0,0", "fu");
            (_fv, _zv) = ParseField(fieldV ?? "0,0", "fv");
            (_fd, _zd) = ParseField(fieldD ?? "0,0", "fd");
            _word = "";
            _h = new[] { BigRational.Zero, BigRational.Zero, BigRational.Zero };
            return;
        }
        _word = (word ?? "ZXY").Trim().ToUpperInvariant();
        if (_word.Length != 3 || _word.Any(c => c is not ('X' or 'Y' or 'Z')))
            throw new ArgumentException($"--word takes three letters from X, Y, Z (sites d, u, v); got \"{word}\".");
        _h = ParseTuple(fields ?? "0,1,1", "h", 3);
    }

    /// <summary>A field as x,y (perpendicular to z) or x,y,z: its planar part and its z part.</summary>
    private static (BigRational[] Planar, BigRational Z) ParseField(string spec, string arg)
    {
        int n = spec.Split(',').Length;
        if (n is not (2 or 3)) throw new ArgumentException($"--{arg} takes x,y or x,y,z; got \"{spec}\".");
        var v = ParseTuple(spec, arg, n);
        return (new[] { v[0], v[1] }, n == 3 ? v[2] : BigRational.Zero);
    }

    private static BigRational[] V3(BigRational[] planar, BigRational z) => new[] { planar[0], planar[1], z };

    private static BigRational[] ParseTuple(string spec, string arg, int count)
    {
        var parts = spec.Split(',', StringSplitOptions.TrimEntries);
        if (parts.Length != count) throw new ArgumentException($"--{arg} takes {count} comma-separated values; got \"{spec}\".");
        return parts.Select(p =>
        {
            var q = p.Split('/');
            var num = BigInteger.Parse(q[0], CultureInfo.InvariantCulture);
            var den = q.Length > 1 ? BigInteger.Parse(q[1], CultureInfo.InvariantCulture) : BigInteger.One;
            return new BigRational(num, den);
        }).ToArray();
    }

    // ---- the two ends, exactly --------------------------------------------------------------------------

    private static (int Phase, int Letter) Mul1(int a, int b)
    {
        if (a == 0) return (0, b);
        if (b == 0) return (0, a);
        if (a == b) return (0, 0);
        bool cyclic = (a, b) is (1, 2) or (2, 3) or (3, 1);
        return (cyclic ? 1 : 3, 6 - a - b);
    }

    private static bool Anticommute(int[] s, int[] t)
    {
        int n = 0;
        for (int i = 0; i < 3; i++) if (s[i] != 0 && t[i] != 0 && s[i] != t[i]) n++;
        return (n & 1) == 1;
    }

    /// <summary>The terms of H: (coefficient, Pauli string over 0 = I, 1 = X, 2 = Y, 3 = Z); the field of site l is
    /// the vector f[l] = (x, y, z), one term per component.</summary>
    private static List<(BigRational C, int[] S)> Terms(BigRational[] j, BigRational[][] f)
    {
        var terms = new List<(BigRational, int[])>();
        var bonds = new[] { (0, 1), (0, 2), (1, 2) };
        for (int b = 0; b < 3; b++)
            for (int c = 1; c <= 3; c++)
            {
                var s = new int[3]; s[bonds[b].Item1] = c; s[bonds[b].Item2] = c;
                terms.Add((j[b], s));
            }
        for (int l = 0; l < 3; l++)
            for (int c = 1; c <= 3; c++)
            {
                var s = new int[3]; s[l] = c;
                terms.Add((f[l][c - 1], s));
            }
        return terms;
    }

    /// <summary>dim of {W real on the strings with d-letter in {I, Z} (near) or {X, Y} (far) : [H, W] = 0}.</summary>
    public static int End(BigRational[] j, BigRational[][] f, bool far) => EndBasis(j, f, far).Count;

    /// <summary>The height a basis is restricted to: every string, or only those with an odd or an even number of
    /// letters X or Y (the cube's k_Z; on the far end, odd height is the pair (u, v) keeping its parity).</summary>
    public enum Height { Any, Odd, Even }

    /// <summary>A basis of that end, each W as its 64 real coefficients on the Pauli strings (index 16·a + 4·b + c
    /// for the letters a, b, c of d, u, v; 0 = I, 1 = X, 2 = Y, 3 = Z). [t, s] = 2·i^k·u for anticommuting strings
    /// with k odd; divided by 2i every entry is ± a coefficient. With <paramref name="height"/> the unknowns are only
    /// the strings of that height, so the kernel is the end's elements of that height.</summary>
    public static List<BigRational[]> EndBasis(BigRational[] j, BigRational[][] f, bool far, Height height = Height.Any)
    {
        static bool Lit(int letter) => letter is 1 or 2;
        var cols = new List<int[]>();
        for (int a = 0; a < 4; a++)
            for (int b = 0; b < 4; b++)
                for (int c = 0; c < 4; c++)
                {
                    if (Lit(a) != far) continue;
                    int lit = (Lit(a) ? 1 : 0) + (Lit(b) ? 1 : 0) + (Lit(c) ? 1 : 0);    // the string's height k_Z
                    if (height == Height.Odd && lit % 2 == 0 || height == Height.Even && lit % 2 == 1) continue;
                    cols.Add(new[] { a, b, c });
                }
        var rows = new Dictionary<int, BigRational[]>();
        foreach (var (coef, t) in Terms(j, f))
        {
            if (coef.IsZero) continue;
            for (int col = 0; col < cols.Count; col++)
            {
                var s = cols[col];
                if (!Anticommute(t, s)) continue;
                int phase = 0, key = 0;
                for (int i = 0; i < 3; i++)
                {
                    var (p, letter) = Mul1(t[i], s[i]);
                    phase += p; key = key * 4 + letter;
                }
                if (!rows.TryGetValue(key, out var row)) rows[key] = row = Enumerable.Repeat(BigRational.Zero, cols.Count).ToArray();
                row[col] = row[col] + ((phase & 3) == 1 ? coef : -coef);
            }
        }
        List<BigRational[]> kernel;
        if (rows.Count == 0)
            kernel = Enumerable.Range(0, cols.Count).Select(c =>
            {
                var e = Enumerable.Repeat(BigRational.Zero, cols.Count).ToArray(); e[c] = BigRational.One; return e;
            }).ToList();
        else
        {
            var m = new BigRational[rows.Count, cols.Count];
            int r = 0;
            foreach (var row in rows.Values) { for (int c = 0; c < cols.Count; c++) m[r, c] = row[c]; r++; }
            kernel = BigRationalLinearAlgebra.Nullspace(m);
        }
        return kernel.Select(k =>
        {
            var w = Enumerable.Repeat(BigRational.Zero, 64).ToArray();
            for (int c = 0; c < cols.Count; c++) w[16 * cols[c][0] + 4 * cols[c][1] + cols[c][2]] = k[c];
            return w;
        }).ToList();
    }

    /// <summary>The far element's operator Schmidt ranks across d | uv, u | dv and v | du, where the row pairs
    /// through a one-dimensional far end (else null: a row that does not pair has no mirror at all, and a larger far
    /// end leaves the identity's image open).</summary>
    public sealed record FarLocality(int DUv, int UDv, int VDu)
    {
        public bool Product => DUv == 1 && UDv == 1 && VDu == 1;
    }

    /// <summary>The kind patterns of the far element where the row pairs through one far element (else null): per
    /// string the bits (d, u, v), 0 for a letter in {I, Z} and 1 for one in {X, Y}, the per-site share of the cube's
    /// k_Z; a product's patterns form a product set. Sorted, distinct.</summary>
    public static IReadOnlyList<string>? ReadFarPatterns(BigRational[] j, BigRational[][] f)
    {
        var far = EndBasis(j, f, true);
        if (far.Count != 1 || End(j, f, false) != 1) return null;
        static char Kind(int letter) => letter is 1 or 2 ? '1' : '0';
        return Enumerable.Range(0, 64).Where(s => !far[0][s].IsZero)
            .Select(s => $"{Kind(s / 16)}{Kind(s / 4 % 4)}{Kind(s % 4)}").Distinct().OrderBy(p => p, StringComparer.Ordinal).ToList();
    }

    public static FarLocality? ReadFarLocality(BigRational[] j, BigRational[][] f)
    {
        var far = EndBasis(j, f, true);
        if (far.Count != 1 || End(j, f, false) != 1) return null; // near = far = 1: the row pairs, one far element
        var w = far[0];
        return new FarLocality(OperatorSchmidtRank.Across(w, 3, new[] { 0 }), OperatorSchmidtRank.Across(w, 3, new[] { 1 }),
            OperatorSchmidtRank.Across(w, 3, new[] { 2 }));
    }

    // ---- the sheet and blindness ------------------------------------------------------------------------

    /// <summary>The blind dimension of the dephased seat d: 3 − rank [e_d, 𝓛e_d, 𝓛²e_d] for the signed Laplacian 𝓛
    /// of the couplings (F157's count), exact over ℚ and read without the factor (J_du − J_dv)·e₂.</summary>
    public static int BlindDimension(BigRational[] j)
    {
        var w = new[,] { { BigRational.Zero, j[0], j[1] }, { j[0], BigRational.Zero, j[2] }, { j[1], j[2], BigRational.Zero } };
        var lap = new BigRational[3, 3];
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
                lap[a, b] = a == b ? w[a, 0] + w[a, 1] + w[a, 2] : -w[a, b];
        var krylov = new BigRational[3, 3];
        var v = new[] { BigRational.One, BigRational.Zero, BigRational.Zero };
        for (int k = 0; k < 3; k++)
        {
            for (int a = 0; a < 3; a++) krylov[a, k] = v[a];
            v = Enumerable.Range(0, 3).Select(a => lap[a, 0] * v[0] + lap[a, 1] * v[1] + lap[a, 2] * v[2]).ToArray();
        }
        return 3 - OperatorSchmidtRank.RankOverQ(krylov);
    }

    private static BigRational Cross(BigRational[] a, BigRational[] b) => a[0] * b[1] - a[1] * b[0];
    private static BigRational Norm2(BigRational[] a) => a[0] * a[0] + a[1] * a[1];

    /// <summary>One row read for the paragraph "The sheet and blindness, at N = 3 and N = 4": the blind dimension of d,
    /// the far end by height (its elements of odd height, of even height, and all of them, so a far end not spanned by
    /// elements of definite height shows as All above Odd + Even), whether the row lies in the setting (Heisenberg bonds of which
    /// at most one is zero, nonzero planar fields on u and v neither parallel nor antiparallel, a planar field on d or
    /// none), the rule's prediction there and whether the odd-height count agrees with it.</summary>
    public sealed record SheetReading(int Blind, int FarOdd, int FarEven, int FarAll, bool InSetting, bool Predicted, bool Agrees);

    /// <summary>The rule. With no field on d: a far element of odd height exists exactly when d is blind and
    /// |f_u| = |f_v|. With a planar field on d: exactly on B (J_du = J_dv, |f_u| = |f_v|) with f_d on the line of
    /// f_u + f_v. <paramref name="without"/> drops one condition for the planted mutations: 'b' blindness (or B's
    /// couplings), 'l' the equal lengths, 'a' the axis of f_d.</summary>
    public static SheetReading ReadSheet(BigRational[] j, BigRational[] fd, BigRational[] fu, BigRational[] fv, char? without = null)
    {
        var f = PlanarFields(fd, fu, fv);
        int blind = BlindDimension(j);
        int odd = EndBasis(j, f, true, Height.Odd).Count, even = EndBasis(j, f, true, Height.Even).Count;
        int all = EndBasis(j, f, true).Count;
        bool inSetting = j.Count(x => x.IsZero) <= 1 && !Norm2(fu).IsZero && !Norm2(fv).IsZero && !Cross(fu, fv).IsZero;
        bool lengths = without == 'l' || Norm2(fu) == Norm2(fv);
        bool predicted;
        if (fd.All(x => x.IsZero))
            predicted = (without == 'b' || blind > 0) && lengths;
        else
        {
            var bisector = new[] { fu[0] + fv[0], fu[1] + fv[1] };
            predicted = (without == 'b' || j[0] == j[1]) && lengths && (without == 'a' || Cross(fd, bisector).IsZero);
        }
        return new SheetReading(blind, odd, even, all, inSetting, predicted, !inSetting || (odd >= 1) == predicted);
    }

    /// <summary>The first bullet's closed form at a row of B or C with |f_u| = |f_v| and the fields neither parallel
    /// nor antiparallel (else null), as 64 real coefficients: W = (n_swap·σ_d) ⊗ SWAP′_uv·X′_uX′_v + (n_prod·σ_d) ⊗
    /// X′_uX′_v with SWAP′·X′X′ = (1 + X′X′ − Y′Y′ − ZZ)/2. At equal lengths everything is rational:
    /// X′_uX′_v = (f_u·σ)(f_v·σ)/|f|², Y′ the letter of ẑ × f̂, n_prod ∝ (J_du + J_uv)·f_u + J_uv·f_v and
    /// ζ_swap = 2i·J_uv·sin θ₋·ζ_prod/(J_du − J_dv) with sin θ₋ = (f_u,y f_v,x − f_u,x f_v,y)/|f|² on C; on B
    /// n_prod = 0 and n_swap ∝ f_u + f_v, the bisector.</summary>
    public static BigRational[]? ClosedForm(BigRational[] j, BigRational[] fu, BigRational[] fv)
    {
        var l2 = Norm2(fu);
        if (j.Count(x => x.IsZero) > 1 || l2.IsZero || Norm2(fv) != l2 || Cross(fu, fv).IsZero) return null;
        BigRational[] nSwap, nProd;
        var e2 = j[0] * j[1] + j[0] * j[2] + j[1] * j[2];
        if (j[0] == j[1])
        {
            nProd = new[] { BigRational.Zero, BigRational.Zero };
            nSwap = new[] { fu[0] + fv[0], fu[1] + fv[1] };
        }
        else if (e2.IsZero)
        {
            nProd = new[] { (j[0] + j[2]) * fu[0] + j[2] * fv[0], (j[0] + j[2]) * fu[1] + j[2] * fv[1] };
            var sinMinus = (fu[1] * fv[0] - fu[0] * fv[1]) / l2;
            var k = 2 * j[2] * sinMinus / (j[0] - j[1]);
            nSwap = new[] { -k * nProd[1], k * nProd[0] };      // i·ζ_prod as a vector: (a, b) -> (−b, a)
        }
        else return null;
        // operators on (u, v), 16 real coefficients at 4·b + c
        var xx = new BigRational[16]; var yy = new BigRational[16];
        for (int s = 0; s < 16; s++) { xx[s] = BigRational.Zero; yy[s] = BigRational.Zero; }
        var yu = new[] { -fu[1], fu[0] }; var yv = new[] { -fv[1], fv[0] };
        for (int a = 0; a < 2; a++)
            for (int b = 0; b < 2; b++)
            {
                xx[4 * (a + 1) + (b + 1)] = fu[a] * fv[b] / l2;
                yy[4 * (a + 1) + (b + 1)] = yu[a] * yv[b] / l2;
            }
        var swapXX = new BigRational[16];
        for (int s = 0; s < 16; s++) swapXX[s] = (xx[s] - yy[s]) / 2;
        swapXX[0] = swapXX[0] + new BigRational(1, 2);
        swapXX[15] = swapXX[15] - new BigRational(1, 2);
        var w = new BigRational[64];
        for (int s = 0; s < 64; s++) w[s] = BigRational.Zero;
        for (int a = 0; a < 2; a++)
            for (int s = 0; s < 16; s++)
                w[16 * (a + 1) + s] = nSwap[a] * swapXX[s] + nProd[a] * xx[s];
        return w;
    }

    /// <summary>The closed form read against the far end: whether it lies there, whether it spans it (the far end
    /// one-dimensional), whether W² is a positive multiple of 1, and its operator Schmidt rank across d | uv.</summary>
    public sealed record ClosedFormReading(bool InFarEnd, bool SpansFarEnd, bool SquareIsScalar, int RankDUv);

    /// <summary>The closed form at a row (null where <see cref="ClosedForm"/> gives none), read against the row's
    /// far end with no field on d.</summary>
    public static ClosedFormReading? ReadClosedForm(BigRational[] j, BigRational[] fu, BigRational[] fv)
    {
        var w = ClosedForm(j, fu, fv);
        if (w is null) return null;
        var far = EndBasis(j, PlanarFields(fu, fv), true);
        var stacked = new BigRational[far.Count + 1, 64];
        for (int r = 0; r < far.Count; r++) for (int s = 0; s < 64; s++) stacked[r, s] = far[r][s];
        for (int s = 0; s < 64; s++) stacked[far.Count, s] = w[s];
        bool inFar = OperatorSchmidtRank.RankOverQ(stacked) == far.Count;
        var (re, im) = Square(w);
        bool scalar = re[0].Sign > 0 && Enumerable.Range(1, 63).All(s => re[s].IsZero) && im.All(x => x.IsZero);
        return new ClosedFormReading(inFar, inFar && far.Count == 1, scalar, OperatorSchmidtRank.Across(w, 3, new[] { 0 }));
    }

    /// <summary>W·W on the 64 strings, real and imaginary parts, by the one-site products of <see cref="Mul1"/>.</summary>
    private static (BigRational[] Re, BigRational[] Im) Square(BigRational[] w)
    {
        var re = Enumerable.Repeat(BigRational.Zero, 64).ToArray();
        var im = Enumerable.Repeat(BigRational.Zero, 64).ToArray();
        for (int s = 0; s < 64; s++)
        {
            if (w[s].IsZero) continue;
            for (int t = 0; t < 64; t++)
            {
                if (w[t].IsZero) continue;
                int phase = 0, key = 0;
                foreach (int site in new[] { 0, 1, 2 })
                {
                    int ls = s / (site == 0 ? 16 : site == 1 ? 4 : 1) % 4, lt = t / (site == 0 ? 16 : site == 1 ? 4 : 1) % 4;
                    var (p, letter) = Mul1(ls, lt);
                    phase += p; key = key * 4 + letter;
                }
                var c = w[s] * w[t];
                switch (phase & 3)
                {
                    case 0: re[key] = re[key] + c; break;
                    case 1: im[key] = im[key] + c; break;
                    case 2: re[key] = re[key] - c; break;
                    default: im[key] = im[key] - c; break;
                }
            }
        }
        return (re, im);
    }

    /// <summary>The letter setting's end: site l carries h_l along the letter word[l].</summary>
    public static int End(string word, BigRational[] j, BigRational[] h, bool far) =>
        End(j, Enumerable.Range(0, 3).Select(l => Vec(word[l], h[l])).ToArray(), far);

    /// <summary>The planar setting's fields as site vectors: none on d, (x, y, 0) on u and v.</summary>
    public static BigRational[][] PlanarFields(BigRational[] fu, BigRational[] fv) =>
        PlanarFields(new[] { BigRational.Zero, BigRational.Zero }, fu, fv);

    /// <summary>The planar setting with a field on d as well: (x, y, 0) on every site.</summary>
    public static BigRational[][] PlanarFields(BigRational[] fd, BigRational[] fu, BigRational[] fv) => new[]
    {
        new[] { fd[0], fd[1], BigRational.Zero },
        new[] { fu[0], fu[1], BigRational.Zero },
        new[] { fv[0], fv[1], BigRational.Zero },
    };

    // ---- the classes ------------------------------------------------------------------------------------

    /// <summary>The letter class a row lies in (A, B or C, the first that holds), or null. <paramref name="without"/>
    /// leaves one class out, for the planted mutation in the tests.</summary>
    public static char? Class(string word, BigRational[] j, BigRational[] h, char? without = null)
    {
        var f = Enumerable.Range(0, 3).Select(l => Vec(word[l], h[l])).ToArray();
        foreach (int p in new[] { 0, 1 })
            if (without != 'A' && f.All(v => Enumerable.Range(0, 3).All(q => q == p || v[q].IsZero))) return 'A';
        var rotations = new Func<BigRational[], BigRational[]>[]
        {
            v => new[] { v[0], -v[1], -v[2] }, v => new[] { -v[0], v[1], -v[2] },
            v => new[] { v[1], v[0], -v[2] }, v => new[] { -v[1], -v[0], -v[2] },
        };
        if (without != 'B' && j[0] == j[1] && rotations.Any(R => Same(R(f[0]), f[0]) && Same(R(f[1]), f[2]))) return 'B';
        var e2 = j[0] * j[1] + j[0] * j[2] + j[1] * j[2];
        if (without != 'C' && e2.IsZero && f[0].All(x => x.IsZero) && f[1][2].IsZero && f[2][2].IsZero
            && Norm(f[1]) == Norm(f[2])) return 'C';
        return null;
    }

    /// <summary>The planar class a row lies in (A, B, C or E, the first that holds), or null; <paramref name="without"/>
    /// as in <see cref="Class"/>.</summary>
    public static char? PlanarClass(BigRational[] j, BigRational[] fu, BigRational[] fv, char? without = null)
    {
        BigRational s = j[0], t = j[1], r = j[2];
        var nu = fu[0] * fu[0] + fu[1] * fu[1];
        var nv = fv[0] * fv[0] + fv[1] * fv[1];
        var dot = fu[0] * fv[0] + fu[1] * fv[1];
        var e2 = s * t + s * r + t * r;
        if (without != 'A' && (fu[0] * fv[1] - fu[1] * fv[0]).IsZero) return 'A';
        if (without != 'B' && s == t && nu == nv) return 'B';
        if (without != 'C' && e2.IsZero && nu == nv) return 'C';
        var r1 = r * (s - t) * (s - t) - s * t * (s + t);
        var r2 = dot + 2 * e2;
        var r3 = (s + r) * nu + (t + r) * nv + 2 * (s + t + r) * dot;
        if (without != 'E' && r1.IsZero && r2.IsZero && r3.IsZero) return 'E';
        return null;
    }

    /// <summary>The class of a row with a planar field f_d ≠ 0 on d (A, B, D or S, the first that holds), or null;
    /// D stands for D and for its mirror with u and v exchanged; <paramref name="without"/> as in <see cref="Class"/>.</summary>
    public static char? FieldOnDClass(BigRational[] j, BigRational[] fd, BigRational[] fu, BigRational[] fv, char? without = null)
    {
        if (fd.All(x => x.IsZero))
            throw new ArgumentException("FieldOnDClass reads rows with a field on d; with f_d = 0 the planar rule is PlanarClass.");
        BigRational s = j[0], t = j[1], r = j[2];
        if (without != 'A' && Cross(fd, fu).IsZero && Cross(fd, fv).IsZero) return 'A';
        var nn = Norm2(fd);
        BigRational Mirror(BigRational[] f, int k) => 2 * Dot(f, fd) * fd[k] - nn * f[k];   // nn · (R_fd f)_k
        if (without != 'B' && s == t && Mirror(fu, 0) == nn * fv[0] && Mirror(fu, 1) == nn * fv[1]) return 'B';
        // d at an end of the path: the missing coupling a, the present one b; fEnd on the path's other end, fMid on the middle site
        bool PathEnd(BigRational a, BigRational b, BigRational[] fEnd, BigRational[] fMid) =>
            a.IsZero && !b.IsZero && !r.IsZero && Dot(fd, fEnd).IsZero
            && (fd[0] + fEnd[0] + fMid[0]).IsZero && (fd[1] + fEnd[1] + fMid[1]).IsZero;
        if (without != 'D' && (PathEnd(s, t, fu, fv) || PathEnd(t, s, fv, fu))) return 'D';
        if (without != 'S' && s == t && fu[0] == fv[0] && fu[1] == fv[1]) return 'S';
        return null;
    }

    /// <summary>The class of a row off the plane (fields (x, y, z), some z part nonzero): null when f_d has a z part (no
    /// row pairs, F158 §(f5)); otherwise B, J_du = J_dv with f_v the image of f_u under the pi rotation about some axis
    /// n ⊥ z, along f_d when f_d ≠ 0; then, with a planar f_d ≠ 0, S (J_du = J_dv, f_u = f_v: a far element,
    /// singular); else null. <paramref name="without"/> as in <see cref="Class"/>.</summary>
    public static char? OffPlaneClass(BigRational[] j, BigRational[] fd, BigRational[] fu, BigRational[] fv, char? without = null)
    {
        if (fd[2].IsZero && fu[2].IsZero && fv[2].IsZero)
            throw new ArgumentException("OffPlaneClass reads rows with a z part; with every field perpendicular to z the " +
                                        "planar rules are PlanarClass and FieldOnDClass.");
        if (!fd[2].IsZero || j[0] != j[1]) return null;
        bool noFd = fd[0].IsZero && fd[1].IsZero;
        var nn = Norm2(fd);
        bool mirror = noFd
            ? Norm2(fu) == Norm2(fv)                                            // the planar parts of one length
            : 2 * Dot(fu, fd) * fd[0] - nn * fu[0] == nn * fv[0] && 2 * Dot(fu, fd) * fd[1] - nn * fu[1] == nn * fv[1];
        if (without != 'B' && mirror && fv[2] == -fu[2]) return 'B';
        if (without != 'S' && !noFd && Same(fu, fv)) return 'S';
        return null;
    }

    private static BigRational Dot(BigRational[] a, BigRational[] b) => a[0] * b[0] + a[1] * b[1];

    private static BigRational[] Vec(char letter, BigRational h)
    {
        var v = new[] { BigRational.Zero, BigRational.Zero, BigRational.Zero };
        v["XYZ".IndexOf(letter)] = h;
        return v;
    }

    private static bool Same(BigRational[] a, BigRational[] b) => a.Zip(b).All(p => p.First == p.Second);
    private static BigRational Norm(BigRational[] v) => v.Aggregate(BigRational.Zero, (s, x) => s + x * x);

    // ---- one reading ------------------------------------------------------------------------------------

    /// <summary>One row read: its two ends, the class it lies in, whether the rule and the ends agree. With a field
    /// on d the class may be S, whose rows hold a far element and do not pair.</summary>
    public sealed record Reading(int Near, int Far, bool Palindrome, char? InClass, bool Agrees);

    public static Reading ReadRow(string word, BigRational[] j, BigRational[] h, char? without = null)
    {
        int near = End(word, j, h, false), far = End(word, j, h, true);
        bool pal = far >= 1 && near == far;
        var cls = Class(word, j, h, without);
        return new Reading(near, far, pal, cls, pal == (cls is not null));
    }

    /// <summary>A planar row with a field on d: its two ends and the rule of the section "The triangle with a planar
    /// field on d" (pairs exactly in A, B, D; a far element exactly in A, B, D, S); with f_d = 0 the planar rule as in
    /// the overload without it.</summary>
    public static Reading ReadPlanarRow(BigRational[] j, BigRational[] fd, BigRational[] fu, BigRational[] fv, char? without = null)
    {
        if (fd.All(x => x.IsZero)) return ReadPlanarRow(j, fu, fv, without);
        var f = PlanarFields(fd, fu, fv);
        int near = End(j, f, false), far = End(j, f, true);
        bool pal = far >= 1 && near == far;
        var cls = FieldOnDClass(j, fd, fu, fv, without);
        bool agrees = pal == (cls is 'A' or 'B' or 'D') && (far >= 1) == (cls is not null);
        return new Reading(near, far, pal, cls, agrees);
    }

    public static Reading ReadPlanarRow(BigRational[] j, BigRational[] fu, BigRational[] fv, char? without = null)
    {
        var f = PlanarFields(fu, fv);
        int near = End(j, f, false), far = End(j, f, true);
        bool pal = far >= 1 && near == far;
        var cls = PlanarClass(j, fu, fv, without);
        return new Reading(near, far, pal, cls, pal == (cls is not null));
    }

    /// <summary>A row off the plane (fields (x, y, z), some z part nonzero): its two ends and the rule of the section
    /// "The triangle with fields off the plane" (pairs exactly in B; with a planar f_d ≠ 0 and J_du = J_dv a far element
    /// exactly in B and S).</summary>
    public static Reading ReadOffPlaneRow(BigRational[] j, BigRational[] fd, BigRational[] fu, BigRational[] fv, char? without = null)
    {
        var f = new[] { fd, fu, fv };
        int near = End(j, f, false), far = End(j, f, true);
        bool pal = far >= 1 && near == far;
        var cls = OffPlaneClass(j, fd, fu, fv, without);
        bool farDecided = fd[2].IsZero && !(fd[0].IsZero && fd[1].IsZero) && j[0] == j[1];
        bool agrees = pal == (cls == 'B') && (!farDecided || (far >= 1) == (cls is 'B' or 'S'));
        return new Reading(near, far, pal, cls, agrees);
    }

    private Reading? _reading;
    public Reading Read() => _reading ??= _fu is null ? ReadRow(_word, _j, _h)
        : OffPlane ? ReadOffPlaneRow(_j, V3(_fd!, _zd), V3(_fu, _zu), V3(_fv!, _zv))
        : ReadPlanarRow(_j, _fd!, _fu, _fv!);

    private BigRational[][] Fields() => _fu is null
        ? Enumerable.Range(0, 3).Select(l => Vec(_word[l], _h[l])).ToArray()
        : OffPlane ? new[] { V3(_fd!, _zd), V3(_fu, _zu), V3(_fv!, _zv) }
        : PlanarFields(_fd!, _fu, _fv!);

    private FarLocality? _locality;
    private bool _localityRead;
    public FarLocality? ReadFarLocality()
    {
        if (!_localityRead) { _locality = ReadFarLocality(_j, Fields()); _localityRead = true; }
        return _locality;
    }

    // ---- the grids --------------------------------------------------------------------------------------

    private static BigRational Q(long p, long q = 1) => new(p, q);

    /// <summary>Every connected row of the letter grid: the 27 words, couplings equal, opposite, reciprocal (e₂ = 0,
    /// alone and on the swap branch), one zero and generic, fields equal, opposite, zero and generic.</summary>
    public static IEnumerable<(string Word, BigRational[] J, BigRational[] H)> Grid()
    {
        var couplings = new[]
        {
            new[] { Q(1), Q(2), Q(3) }, new[] { Q(2), Q(2), Q(3) }, new[] { Q(2), Q(-2), Q(3) },
            new[] { Q(3), Q(6), Q(-2) }, new[] { Q(1), Q(-2), Q(-2) }, new[] { Q(2), Q(2), Q(-1) },
            new[] { Q(0), Q(2), Q(3) }, new[] { Q(2), Q(5), Q(-10, 7) },
        };
        var fields = new[]
        {
            new[] { Q(0), Q(1), Q(1) }, new[] { Q(0), Q(1), Q(-1) }, new[] { Q(1), Q(1), Q(1) },
            new[] { Q(0), Q(2), Q(3) }, new[] { Q(2), Q(0), Q(0) }, new[] { Q(1), Q(2), Q(2) },
        };
        foreach (var w in from a in "XYZ" from b in "XYZ" from c in "XYZ" select $"{a}{b}{c}")
            foreach (var j in couplings)
                foreach (var h in fields)
                    yield return (w, j, h);
    }

    /// <summary>The planar grid's couplings: generic, swap, two reciprocal ones, four on R1 (w = 1, its swap, w = ½,
    /// the w = 1 row scaled by two), the corner J_uv = 0 at two scales, d at an end, one row just off R1, and one off R1
    /// where R2 and R3 hold for the last field pair (R1 = 11), so E's first relation is tested on its own.</summary>
    public static readonly BigRational[][] PlanarCouplings =
    {
        new[] { Q(1), Q(2), Q(3) }, new[] { Q(2), Q(2), Q(3) }, new[] { Q(3), Q(6), Q(-2) }, new[] { Q(2), Q(5), Q(-10, 7) },
        new[] { Q(1), Q(2), Q(6) }, new[] { Q(2), Q(1), Q(6) }, new[] { Q(1), Q(3), Q(3) }, new[] { Q(2), Q(4), Q(12) },
        new[] { Q(2), Q(-2), Q(0) }, new[] { Q(4), Q(-4), Q(0) }, new[] { Q(0), Q(2), Q(3) }, new[] { Q(1), Q(2), Q(7) },
        new[] { Q(-4), Q(-1), Q(-1) },
    };

    /// <summary>The planar grid's field pairs (f_u, f_v): parallel, one zero, equal lengths at two angles, generic;
    /// the E row of J = (1, 2, 6) with its mirror, its turn by (3/5, 4/5) about z, its swap (for J = (2, 1, 6)), its
    /// double (for J = (2, 4, 12)) and a perturbation; the corner at κ = 2 in the symmetric gauge and turned, at κ = 4
    /// scaled to J = (4, −4, 0), and a perturbation; and the pair with R2 = R3 = 0 on J = (−4, −1, −1).</summary>
    public static readonly (BigRational[] Fu, BigRational[] Fv)[] PlanarFieldPairs =
    {
        (new[] { Q(1), Q(2) }, new[] { Q(2), Q(4) }), (new[] { Q(0), Q(0) }, new[] { Q(3), Q(1) }),
        (new[] { Q(3), Q(4) }, new[] { Q(5), Q(0) }), (new[] { Q(3), Q(4) }, new[] { Q(4), Q(3) }),
        (new[] { Q(1), Q(2) }, new[] { Q(3), Q(1) }),
        (new[] { Q(8), Q(0) }, new[] { Q(-5), Q(3) }), (new[] { Q(8), Q(0) }, new[] { Q(-5), Q(-3) }),
        (new[] { Q(24, 5), Q(32, 5) }, new[] { Q(-27, 5), Q(-11, 5) }), (new[] { Q(-5), Q(3) }, new[] { Q(8), Q(0) }),
        (new[] { Q(16), Q(0) }, new[] { Q(-10), Q(6) }), (new[] { Q(8), Q(0) }, new[] { Q(-5), Q(4) }),
        (new[] { Q(3), Q(1) }, new[] { Q(3), Q(-1) }), (new[] { Q(1), Q(4) }, new[] { Q(4), Q(1) }),
        (new[] { Q(9), Q(7) }, new[] { Q(9), Q(-7) }), (new[] { Q(3), Q(1) }, new[] { Q(3), Q(-2) }),
        (new[] { Q(6), Q(0) }, new[] { Q(-3), Q(3) }),
    };

    public static IEnumerable<(BigRational[] J, BigRational[] Fu, BigRational[] Fv)> PlanarGrid() =>
        from j in PlanarCouplings from p in PlanarFieldPairs select (j, p.Fu, p.Fv);

    public sealed record GridReading(int Rows, int Palindromic, int A, int B, int C, int E, int Disagreements);

    public static GridReading ReadGrid(char? without = null) =>
        Tally(Grid().Select(g => ReadRow(g.Word, g.J, g.H, without)));

    public static GridReading ReadPlanarGrid(char? without = null) =>
        Tally(PlanarGrid().Select(g => ReadPlanarRow(g.J, g.Fu, g.Fv, without)));

    /// <summary>The grid with a field on d: couplings generic, on the swap, opposite (J_du = −J_dv, at J_uv ≠ 0 and = 0),
    /// reciprocal, with d at either end of a path and with d in the middle (J_uv = 0); fields on d in three directions;
    /// field pairs on f_d's line, one zero, generic, B's mirror pair about f_d and one perturbed, the singlet pair f_u = f_v
    /// and one perturbed, D's pairs for each f_d (f_u ⊥ f_d, f_v = −(f_d + f_u), and the same with u and v exchanged)
    /// and two perturbations of them.</summary>
    public static IEnumerable<(BigRational[] J, BigRational[] Fd, BigRational[] Fu, BigRational[] Fv)> FieldOnDGrid()
    {
        var couplings = new[]
        {
            new[] { Q(1), Q(2), Q(3) }, new[] { Q(2), Q(2), Q(3) }, new[] { Q(2), Q(-2), Q(3) }, new[] { Q(2), Q(-2), Q(0) },
            new[] { Q(3), Q(6), Q(-2) }, new[] { Q(0), Q(2), Q(3) }, new[] { Q(-3), Q(0), Q(5) }, new[] { Q(1), Q(3), Q(0) },
        };
        var fds = new[] { new[] { Q(1), Q(0) }, new[] { Q(2), Q(1) }, new[] { Q(-1), Q(3) } };
        foreach (var j in couplings)
            foreach (var fd in fds)
            {
                var perp = new[] { -fd[1], fd[0] };
                var nn = Norm2(fd);
                BigRational[] M(BigRational[] f) => new[] { 2 * Dot(f, fd) * fd[0] - nn * f[0], 2 * Dot(f, fd) * fd[1] - nn * f[1] };
                BigRational[] S(BigRational a, BigRational[] v) => new[] { a * v[0], a * v[1] };
                BigRational[] Add(BigRational[] a, BigRational[] b) => new[] { a[0] + b[0], a[1] + b[1] };
                var g = new[] { Q(1), Q(2) };
                var x = new[] { Q(1), Q(0) };
                var dU = S(Q(3), perp);
                var dV = new[] { -(fd[0] + dU[0]), -(fd[1] + dU[1]) };
                var pairs = new (BigRational[] Fu, BigRational[] Fv)[]
                {
                    (S(Q(2), fd), S(Q(-1), fd)), (new[] { Q(0), Q(0) }, S(Q(3), fd)), (new[] { Q(3), Q(1) }, new[] { Q(-1), Q(2) }),
                    (S(nn, g), M(g)), (S(nn, g), Add(M(g), x)), (g, g), (g, Add(g, x)),
                    (dU, dV), (dV, dU), (dU, Add(dV, x)), (Add(dU, fd), Add(dV, S(Q(-1), fd))),
                };
                foreach (var (fu, fv) in pairs) yield return (j, fd, fu, fv);
            }
    }

    public sealed record FieldOnDGridReading(int Rows, int Palindromic, int A, int B, int D, int S, int Disagreements);

    public static FieldOnDGridReading ReadFieldOnDGrid(char? without = null)
    {
        int rows = 0, pal = 0, a = 0, b = 0, d = 0, sg = 0, bad = 0;
        foreach (var (j, fd, fu, fv) in FieldOnDGrid())
        {
            var r = ReadPlanarRow(j, fd, fu, fv, without);
            rows++;
            if (r.Palindrome) pal++;
            switch (r.InClass) { case 'A': a++; break; case 'B': b++; break; case 'D': d++; break; case 'S': sg++; break; }
            if (!r.Agrees) bad++;
        }
        return new FieldOnDGridReading(rows, pal, a, b, d, sg, bad);
    }

    /// <summary>The grid off the plane: couplings generic, on the swap (at J_uv ≠ 0 and = 0), opposite (J_du = −J_dv, at
    /// J_uv ≠ 0 and = 0), reciprocal, with d at an end and in the middle of a path, and on the word branch
    /// J_du·J_dv + 3J_uv(J_du + J_dv) = 0; fields on d none, in two planar directions and two with a z part; field pairs
    /// with z parts: B's pair for each f_d, one perturbed and one with the z part's sign kept, the singlet pair and its
    /// opposite, a z part on u alone, equal z parts at equal lengths, a pair on the stratum r = 0 of J = (1, 3, 0), a
    /// pair along z, a generic one, and the pair on which, at the branch coupling (6, −3, 2), of the three
    /// similarity relations only J_dv·q_u + J_du·q_v = 0 fails.</summary>
    public static IEnumerable<(BigRational[] J, BigRational[] Fd, BigRational[] Fu, BigRational[] Fv)> OffPlaneGrid()
    {
        BigRational[] V(long x, long y, long z) => new[] { Q(x), Q(y), Q(z) };
        var couplings = new[]
        {
            V(1, 2, 3), V(2, 2, 3), V(2, -2, 3), V(2, -2, 0), V(3, 6, -2), V(0, 2, 3), V(1, 3, 0), V(6, -3, 2), V(2, 2, 0),
        };
        var fds = new[] { V(0, 0, 0), V(1, 0, 0), V(2, 1, 0), V(0, 0, 1), V(1, 0, 2) };
        foreach (var j in couplings)
            foreach (var fd in fds)
            {
                var nn = Norm2(fd);
                var g = V(1, 2, 1);
                var (bu, bv) = nn.IsZero
                    ? (V(1, 2, 1), V(2, 1, -1))
                    : (new[] { nn * g[0], nn * g[1], nn * g[2] },
                       new[] { 2 * Dot(g, fd) * fd[0] - nn * g[0], 2 * Dot(g, fd) * fd[1] - nn * g[1], -nn * g[2] });
                var pairs = new (BigRational[] Fu, BigRational[] Fv)[]
                {
                    (bu, bv), (bu, new[] { bv[0] + 1, bv[1], bv[2] }), (bu, new[] { bv[0], bv[1], -bv[2] }),
                    (g, g), (g, V(-1, -2, -1)), (V(1, 0, 1), V(2, 1, 0)), (V(1, 2, 1), V(2, 1, 1)),
                    (V(1, 2, 3), V(2, 1, -1)), (V(0, 0, 1), V(0, 0, -1)), (V(3, 1, 2), V(-1, 2, 1)),
                    (V(1, 0, 2), V(4, 0, 4)),
                };
                foreach (var (fu, fv) in pairs) yield return (j, fd, fu, fv);
            }
    }

    public sealed record OffPlaneGridReading(int Rows, int Palindromic, int B, int S, int ZOnD, int Disagreements);

    public static OffPlaneGridReading ReadOffPlaneGrid(char? without = null)
    {
        int rows = 0, pal = 0, b = 0, sg = 0, zd = 0, bad = 0;
        foreach (var (j, fd, fu, fv) in OffPlaneGrid())
        {
            var r = ReadOffPlaneRow(j, fd, fu, fv, without);
            rows++;
            if (r.Palindrome) pal++;
            if (r.InClass == 'B') b++;
            if (r.InClass == 'S') sg++;
            if (!fd[2].IsZero) zd++;
            if (!r.Agrees) bad++;
        }
        return new OffPlaneGridReading(rows, pal, b, sg, zd, bad);
    }

    /// <summary>The sheet grid: every row of the planar grid whose fields on u and v are nonzero and neither parallel
    /// nor antiparallel, once with no field on d and with three fields on d: on the line of f_u + f_v, across it, and
    /// (1, 2).</summary>
    public static IEnumerable<(BigRational[] J, BigRational[] Fd, BigRational[] Fu, BigRational[] Fv)> SheetGrid()
    {
        foreach (var (j, fu, fv) in PlanarGrid())
        {
            if (Norm2(fu).IsZero || Norm2(fv).IsZero || Cross(fu, fv).IsZero) continue;
            var bisector = new[] { fu[0] + fv[0], fu[1] + fv[1] };
            yield return (j, new[] { Q(0), Q(0) }, fu, fv);
            yield return (j, bisector, fu, fv);
            yield return (j, new[] { -bisector[1], bisector[0] }, fu, fv);
            yield return (j, new[] { Q(1), Q(2) }, fu, fv);
        }
    }

    /// <summary>The sheet grid read: rows, rows with a field on d, rows holding a far element of odd height, rows where
    /// the rule and the count disagree, rows whose far end is larger than its odd-height part (so it holds an element
    /// of even or of no definite height; rows holding one of even height are counted apart), and the closed form read at every predicted row with no field on d (how many, and how
    /// many fail: not in the far end, W² not a positive scalar, the wrong rank across d | uv, or not spanning a
    /// one-dimensional far end).</summary>
    public sealed record SheetGridReading(int Rows, int WithFieldOnD, int OddElements, int Disagreements,
        int OtherHeights, int ClosedForms, int ClosedFormFailures, int EvenElements);

    public static SheetGridReading ReadSheetGrid(char? without = null)
    {
        int rows = 0, withFd = 0, odd = 0, bad = 0, other = 0, forms = 0, formBad = 0, even = 0;
        foreach (var (j, fd, fu, fv) in SheetGrid())
        {
            var r = ReadSheet(j, fd, fu, fv, without);
            rows++;
            bool noFd = fd.All(x => x.IsZero);
            if (!noFd) withFd++;
            if (r.FarOdd >= 1) odd++;
            if (!r.Agrees) bad++;
            if (r.FarAll > r.FarOdd) other++;
            if (r.FarEven >= 1) even++;
            if (noFd && r.Predicted && without is null)
            {
                forms++;
                var c = ReadClosedForm(j, fu, fv);
                int rank = j[0] == j[1] ? 1 : 2;
                if (c is null || !c.InFarEnd || !c.SquareIsScalar || c.RankDUv != rank || (r.FarAll == 1 && !c.SpansFarEnd)) formBad++;
            }
        }
        return new SheetGridReading(rows, withFd, odd, bad, other, forms, formBad, even);
    }

    private static GridReading Tally(IEnumerable<Reading> readings)
    {
        int rows = 0, pal = 0, a = 0, b = 0, c = 0, e = 0, bad = 0;
        foreach (var r in readings)
        {
            rows++;
            if (r.Palindrome) pal++;
            switch (r.InClass) { case 'A': a++; break; case 'B': b++; break; case 'C': c++; break; case 'E': e++; break; }
            if (!r.Agrees) bad++;
        }
        return new GridReading(rows, pal, a, b, c, e, bad);
    }

    // ---- IInspectable -----------------------------------------------------------------------------------

    public string DisplayName => _fu is null
        ? $"the triangle's palindromic locus at N = 3 (word {_word}, J = {string.Join(", ", _j)}, h = {string.Join(", ", _h)})"
        : OffPlane
            ? $"the triangle's palindromic locus at N = 3 off the plane (J = {string.Join(", ", _j)}, " +
              $"f_u = ({string.Join(", ", V3(_fu, _zu))}), f_v = ({string.Join(", ", V3(_fv!, _zv))}), " +
              (_fd!.All(x => x.IsZero) && _zd.IsZero ? "no field on d)" : $"f_d = ({string.Join(", ", V3(_fd!, _zd))}))")
            : $"the triangle's palindromic locus at N = 3 with planar fields (J = {string.Join(", ", _j)}, " +
              $"f_u = ({string.Join(", ", _fu)}), f_v = ({string.Join(", ", _fv!)}), " +
              (_fd!.All(x => x.IsZero) ? "no field on d)" : $"f_d = ({string.Join(", ", _fd!)}))");

    public string Summary
    {
        get
        {
            var r = Read();
            var loc = ReadFarLocality();
            string locality = loc is null ? "" : string.Format(CultureInfo.InvariantCulture,
                "; far element of Schmidt ranks {0}, {1}, {2} across d|uv, u|dv, v|du{3}", loc.DUv, loc.UDv, loc.VDu,
                loc.Product ? ", a product" : ", no product, so no site-local mirror (conditioned ones aside)");
            bool withFd = _fu is not null && !_fd!.All(x => x.IsZero);
            string where = OffPlane
                ? r.InClass == 'S' ? "in S of the rule off the plane (a far element, singular, no pairing)"
                    : r.InClass is { } ko ? $"in class {ko} of the rule off the plane"
                    : !_zd.IsZero ? "a z part on d (Tr(H Z_d) = 8 f_d^z, an odd word of F158 section (f5): no class)"
                    : _fd!.All(x => x.IsZero) ? "in no class of the rule off the plane (with no field on d it rules pairing only)"
                    : "in none of B, S (the rule off the plane)"
                : r.InClass is { } k ? (withFd ? $"in class {k} of the rule with a field on d" : $"in class {k}")
                : _fu is null ? "in none of A, B, C" : withFd ? "in none of A, B, D, S (the rule with a field on d)" : "in none of A, B, C, E";
            return string.Format(CultureInfo.InvariantCulture, "near {0}, far {1}: {2}; {3}; the rule {4}{5}",
                r.Near, r.Far, r.Palindrome ? "palindrome" : "broken", where,
                r.Agrees ? "holds" : "FAILS", locality);
        }
    }

    public InspectablePayload Payload => InspectablePayload.Empty;

    public IEnumerable<IInspectable> Children
    {
        get
        {
            var loc = ReadFarLocality();
            yield return new InspectableNode("the far element's locality",
                summary: loc is null
                    ? "The row does not pair, so no mirror carries it, or its far end is not one-dimensional, so the " +
                      "identity's image is not fixed; the locality reading is not made."
                    : string.Format(CultureInfo.InvariantCulture,
                        "Operator Schmidt ranks of the far element: {0} across d|uv, {1} across u|dv, {2} across v|du. {3} " +
                        "A mirror, onto −L − 2σ or onto −L† − 2σ, sends the identity onto the far end, so across every " +
                        "cut its own Schmidt rank is at least the element's; a site-factorised one sends it onto a product " +
                        "(F116 §4; in rank form finding 1 of experiments/mirror/THE_CUBE_SITE_BY_SITE.md). Mirrors conditioned on " +
                        "the bits of a site are not covered.",
                        loc.DUv, loc.UDv, loc.VDu,
                        loc.Product ? "It is a product, so a site-local mirror is not ruled out."
                                    : "It is no product, so no site-local mirror carries this row, in any per-site frame."),
                provenance: NodeProvenance.Live);
            if (_fu is not null && !OffPlane)
            {
                var sh = ReadSheet(_j, _fd!, _fu, _fv!);
                var cf = _fd!.All(x => x.IsZero) ? ReadClosedForm(_j, _fu, _fv!) : null;
                var sg = ReadSheetGrid();
                yield return new InspectableNode("the sheet and blindness",
                    summary: string.Format(CultureInfo.InvariantCulture,
                        "Seat d blind of dimension {0} (3 minus the Krylov rank of the signed Laplacian); far elements of odd height {1}, " +
                        "of even height {2}, all {3}. {4}{5} Sheet grid: {6} rows ({7} with a field on d), {8} with a far " +
                        "element of odd height, {9} where the rule and the count disagree, {10} whose far end holds an " +
                        "element of another or of no definite height ({13} of even height); the closed form read at {11} " +
                        "predicted rows with no field on d, {12} failing.",
                        sh.Blind, sh.FarOdd, sh.FarEven, sh.FarAll,
                        !sh.InSetting ? "The row is outside the setting (a field on u or v zero, the two parallel or antiparallel, or two couplings zero), so the rule is not read."
                            : _fd!.All(x => x.IsZero)
                                ? $"The rule (odd height exactly when d is blind and |f_u| = |f_v|) predicts {(sh.Predicted ? "at least one" : "none")} and {(sh.Agrees ? "holds" : "FAILS")}."
                                : $"The rule with a field on d (odd height exactly on B with f_d on the line of f_u + f_v) predicts {(sh.Predicted ? "at least one" : "none")} and {(sh.Agrees ? "holds" : "FAILS")}.",
                        cf is null ? "" : string.Format(CultureInfo.InvariantCulture,
                            " The closed form {0} the far end{1}, W² {2}, rank {3} across d|uv.",
                            cf.InFarEnd ? "lies in" : "is NOT in", cf.SpansFarEnd ? " and spans it" : "",
                            cf.SquareIsScalar ? "a positive multiple of 1" : "NOT scalar", cf.RankDUv),
                        sg.Rows, sg.WithFieldOnD, sg.OddElements, sg.Disagreements, sg.OtherHeights, sg.ClosedForms, sg.ClosedFormFailures,
                        sg.EvenElements),
                    provenance: NodeProvenance.Live);
            }
            var g = ReadGrid();
            yield return new InspectableNode("the letter grid of special loci, recomputed",
                summary: string.Format(CultureInfo.InvariantCulture,
                    "{0} rows over the 27 words: {1} palindromic ({2} in A, {3} in B, {4} in C, first class that " +
                    "holds), {5} rows where the rule and the two ends disagree", g.Rows, g.Palindromic, g.A, g.B, g.C,
                    g.Disagreements), provenance: NodeProvenance.Live);
            var pg = ReadPlanarGrid();
            yield return new InspectableNode("the planar grid, recomputed",
                summary: string.Format(CultureInfo.InvariantCulture,
                    "{0} rows with no field on d and fields perpendicular to z: {1} palindromic ({2} in A, {3} in B, " +
                    "{4} in C, {5} in E, first class that holds), {6} rows where the rule and the two ends disagree",
                    pg.Rows, pg.Palindromic, pg.A, pg.B, pg.C, pg.E, pg.Disagreements), provenance: NodeProvenance.Live);
            var fg = ReadFieldOnDGrid();
            yield return new InspectableNode("the grid with a field on d, recomputed",
                summary: string.Format(CultureInfo.InvariantCulture,
                    "{0} rows with a planar field on d: {1} palindromic ({2} in A, {3} in B, {4} in D, first class that " +
                    "holds), {5} in S (a far element, no pairing), {6} rows where the rule and the two ends disagree",
                    fg.Rows, fg.Palindromic, fg.A, fg.B, fg.D, fg.S, fg.Disagreements), provenance: NodeProvenance.Live);
            var og = ReadOffPlaneGrid();
            yield return new InspectableNode("the grid off the plane, recomputed",
                summary: string.Format(CultureInfo.InvariantCulture,
                    "{0} rows with a z part on some site: {1} palindromic ({2} in B off the plane), {3} in S with a " +
                    "planar field on d (a far element, no pairing), {4} with a z part on d (none pairs), {5} rows where " +
                    "the rule and the two ends disagree",
                    og.Rows, og.Palindromic, og.B, og.S, og.ZOnD, og.Disagreements), provenance: NodeProvenance.Live);
            yield return new InspectableNode("where the exhaustion lives",
                summary: "This witness reads the rules at points. That every palindromic connected row with letter " +
                         "fields lies in A, B or C is the elimination's, certificate " +
                         "simulations/results/n3_palindrome_covering.json (1,305 far leaves, 0 open) and its independent " +
                         "gate simulations/n3_palindrome_covering_gate.py; that with planar fields and none on d it pairs " +
                         "exactly in A, B, C or E is the derivation of the section 'The triangle with planar fields', " +
                         "gate simulations/mirror/n3_planar_field_locus_gate.py; that with a planar field on d it pairs exactly in " +
                         "A, B or D and holds a far element exactly there and in S is the hand derivation of the section " +
                         "'The triangle with a planar field on d', gate simulations/triangle_field_on_d_gate.py; that with a z part " +
                         "on d no row pairs is F158's section (f5), and that with one on u or v a row pairs exactly in B off the " +
                         "plane is the hand derivation of the section 'The triangle with fields off the plane', gate " +
                         "simulations/triangle_z_part_gate.py; that, with nonzero planar fields on u and v neither parallel " +
                         "nor antiparallel and at most one coupling zero, a far element of odd height exists, with no field on d, " +
                         "exactly at a blind seat with fields of one length, " +
                         "and with a field on d exactly when J_du = J_dv, |f_u| = |f_v| and f_d lies on the line of f_u + f_v, " +
                         "is the hand derivation of the paragraph 'The sheet and blindness, at N = 3 and N = 4', gate " +
                         "simulations/blind_seat_sheet_gate.py.");
        }
    }
}
