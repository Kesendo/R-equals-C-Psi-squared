using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Numerics;
using Bond = RCPsiSquared.Core.Symmetry.FluxAreaFifthMomentClaim.Bond;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The seventh centred moment of the generator under cooling and heating at fourth order in the rates, a sum
/// over the triangles of the hopping graph (<c>docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE.md</c>, Theorem 1,
/// with Theorem 2 on <c>docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_PAIRING.md</c>
/// and Theorems 4 and 5 on <c>docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_FIELDS.md</c>;
/// <c>docs/ANALYTICAL_FORMULAS.md</c>, F137, the paragraph that closes the part of degree four). Theorem 4 adds
/// Z fields: the part of degree four does not change, and on the triangle without ZZ the seventh trace gains a part
/// cubic in the arrows (<see cref="FieldCubicCoefficient"/>).
///
/// <para>The setting of <see cref="FluxAreaFifthMomentClaim"/>: N qubits, H = Σ_bonds J(X_aX_b + Y_aY_b) +
/// D(X_aY_b − Y_aX_b) + Δ·Z_aZ_b, cooling σ⁻ at γ↓_l and heating σ⁺ at γ↑_l on site l, no fields (except Theorems 4 and 5, <see cref="FieldCubicCoefficient"/>, <see cref="ClassWalkCubic"/>, <see cref="AnyGraphCubic"/>, <see cref="HopFreeTrace"/>), no dephasing,
/// c = Σ_l (γ↓_l + γ↑_l), t_ab = J + iD the amplitude of the hop a → b, s_l = (γ↓_l + γ↑_l)/2 the height of site l,
/// ω_ab = γ↓_a·γ↑_b − γ↓_b·γ↑_a. The part of Tr((L + c/2)⁷) of degree four in the rates is</para>
///
/// <para>  Σ_triangles 4^N·Im(t_uv·t_vw·t_wu)·Σ_cyc ω_{l,l+1}·(630·|s|² − 420·(s_l² + s_{l+1}²) − 210·s_{l+2}²),</para>
///
/// <para>each triangle walked u → v → w → u, the cyclic sum over its three pairs with l + 2 the opposite corner, |s|²
/// over every site of the graph; on the triangle alone, 13440·Im·Σ_cyc ω_{l,l+1}·(s_l² + s_{l+1}² + 2·s_{l+2}²).
/// With <see cref="TransportSeventhMomentClaim"/>'s part of degree two this is the whole seventh trace, the parts of
/// odd degree and of degree zero and six being zero (F137's three maps and its argument at first order in H). In the integer form the
/// witness reads, with S_l = γ↓_l + γ↑_l: the part of degree four of Tr((2L + c)⁷) is
/// 6720·4^N·Σ_triangles Im·Σ_cyc ω_{l,l+1}·(3·|S|² − 2·(S_l² + S_{l+1}²) − S_{l+2}²).</para>
///
/// <para>On the triangle, on a line of rate points γ↑ = e + m·γ↓ the whole Tr((L + c/2)⁷) is
/// −e·[3360·Im·(1 + m)²·V(γ↓) + 10752·⟨γ↓, b⟩], V(x) = (x₀ − x₁)(x₁ − x₂)(x₂ − x₀) and b_l = Σ_k β_lk the flow of
/// the parent's β; on a line γ↓ = e it is e·[3360·Im·V(γ↑) + 10752·⟨γ↑, b⟩] (Theorem 2). The shear
/// δ_l → δ_l + ν·s_l keeps every ω and every s, so it keeps this part, the part of degree two and the fifth trace, and
/// not the ninth, so not the spectrum.</para>
///
/// <para>Derived in the proof: at this order only the words whose three hops go once round a triangle survive, so the part is Im of the loop
/// times one polynomial in the rates, the same for every triangle, evaluated by an exact fit and by hand on a time circle with
/// the hops on it (each site a two-state process on the arc where its ket and bra agree, the weights 1 and 2 in the ratio of two averages over the hops' positions,
/// the touch rule derived there for the heights and the bonds hanging at the triangle, hopping or ZZ, <see cref="TouchAtOneSite"/> and
/// <see cref="ZzAtOneSite"/>, and through each Pauli term's letter, <see cref="LetterAtOneSite"/> (docs/proofs/PROOF_TOUCH_RULE_LETTERS.md),
/// and, on the triangle's edges, where the touch rule's count does not apply, the bonds' counts read by the circle's two sides,
/// ket and bra, against §5 and §6 of the transport formula's proof (docs/proofs/PROOF_TRANSPORT_FORMULA_LOSS_AND_GAIN.md),
/// read on docs/proofs/PROOF_TOUCH_RULE_EDGES.md); as closed walks on the
/// Pauli letters (one arrow I → Z, three hops, the heights summed as h₃) the sites off a triangle add one constant to
/// every height, and over their letters that leaves the product of the fifth and second traces, nothing connected.</para>
///
/// <para>Live witness: <c>compute/RCPsiSquared.Diagnostics/Foundation/SeventhMomentDegreeFourWitness.cs</c>,
/// <c>inspect --root seventhfour</c>: the part of degree four as the words with four rate letters,
/// 7·Σ over the five necklaces of Tr(A·B^g₁·A·B^g₂·A·B^g₃), with 2L + c = A + B, A the generator at zero rates and B the
/// part linear in the rates, in exact Gaussian integers at N = 3 and 4, beside the proof's gate
/// <c>simulations/seventh_moment_degree_four.py</c> (traces modulo primes, the degrees split by scaling the rates, a
/// fit over all 126 monomials, a walk sum, the time circle of its row (O), N up to 5 for Theorem 1 and up to 6 for Theorem 5); the
/// witness also reads the touch rule at one site (TouchReadings). Parents: <see cref="FluxAreaFifthMomentClaim"/> (μ₅, the
/// product's other factor) and <see cref="TransportSeventhMomentClaim"/> (the part of degree two and the flow b).</para></summary>
public sealed class SeventhMomentDegreeFourClaim : Claim
{
    public FluxAreaFifthMomentClaim Fifth { get; }
    public TransportSeventhMomentClaim DegreeTwo { get; }

    /// <summary>The part of degree four in the rates of Tr((2L + c)⁷) = 128·Tr((L + c/2)⁷), by the closed form:
    /// 6720·4^N·Σ_triangles Im(loop)·Σ_cyc ω_{l,l+1}·(3·|S|² − 2·(S_l² + S_{l+1}²) − S_{l+2}²), S = γ↓ + γ↑.</summary>
    public static BigInteger SeventhDegreeFour(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> cool, IReadOnlyList<long> heat)
    {
        CheckRates(n, cool, heat);
        var t = FluxAreaFifthMomentClaim.HopAmplitudes(n, bonds);
        var s = new BigInteger[n];
        var all = BigInteger.Zero;
        for (int x = 0; x < n; x++)
        {
            s[x] = (BigInteger)cool[x] + heat[x];
            all += s[x] * s[x];
        }
        BigInteger Omega(int a, int b) => (BigInteger)cool[a] * heat[b] - (BigInteger)cool[b] * heat[a];
        var total = BigInteger.Zero;
        for (int u = 0; u < n; u++)
            for (int v = u + 1; v < n; v++)
                for (int w = v + 1; w < n; w++)
                {
                    var im = (t[u, v] * t[v, w] * t[w, u]).Im;
                    if (im.IsZero) continue;
                    int[] c = { u, v, w };
                    var inner = BigInteger.Zero;
                    for (int i = 0; i < 3; i++)
                    {
                        int l = c[i], k = c[(i + 1) % 3], j = c[(i + 2) % 3];
                        inner += Omega(l, k) * (3 * all - 2 * (s[l] * s[l] + s[k] * s[k]) - s[j] * s[j]);
                    }
                    total += im * inner;
                }
        return 6720 * BigInteger.Pow(4, n) * total;
    }

    /// <summary>The whole Tr((2L + c)⁷) from the bonds and the rates alone: the parent's part of degree two plus the part
    /// of degree four.</summary>
    public static BigInteger SeventhCentredTrace(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> cool, IReadOnlyList<long> heat) =>
        TransportSeventhMomentClaim.SeventhDegreeTwo(n, bonds, cool, heat) + SeventhDegreeFour(n, bonds, cool, heat);

    /// <summary>Theorem 4 (c) of the proof: on the triangle without ZZ, with Z fields h_l·Z_l added, the part of
    /// Tr((2L + c)⁷) cubic in the arrows δ_l = (γ↓_l − γ↑_l)/2 is this coefficient times δ₀δ₁δ₂, namely
    /// 128·(−114688)·Re(t₀₁·t₁₂·t₂₀)·(h₀ + h₁ + h₂), independent of the heights; 114688 = 7·2¹⁴, counted on the walks
    /// (224 orders of three hops, three arrows and the field, two starting letters, two directions, each −128).</summary>
    public static BigInteger FieldCubicCoefficient(IReadOnlyList<Bond> bonds, IReadOnlyList<long> fields)
    {
        if (bonds is null) throw new ArgumentNullException(nameof(bonds));
        if (fields is null) throw new ArgumentNullException(nameof(fields));
        if (fields.Count != 3) throw new ArgumentException($"{fields.Count} fields for the triangle's 3 sites", nameof(fields));
        if (bonds.Any(b => b.Delta != 0)) throw new ArgumentException("Theorem 4 (c) is read without ZZ", nameof(bonds));
        var t = FluxAreaFifthMomentClaim.HopAmplitudes(3, bonds);
        var re = (t[0, 1] * t[1, 2] * t[2, 0]).Re;
        return 128 * (BigInteger)(-114688) * re * ((BigInteger)fields[0] + fields[1] + fields[2]);
    }

    /// <summary>Theorem 5 of the proof: with Z fields h_l and ZZ on any graph of these bonds, the part of Tr((2L + c)⁷)
    /// cubic in the arrows δ_l = (γ↓_l − γ↑_l)/2, at the given arrows (128 times the proof's Tr((L + c/2)⁷)), as a sum over
    /// walks of seven steps on the classes I, Z and C of the sites: three arrows, one field, three lowering letters of the
    /// bonds. No generator is built. A coherence letter is a Gaussian integer (X ↔ 1, Y ↔ i): the field at l multiplies it
    /// by 2i·h_l, a ZZ letter C_aZ_b → C_aI_b by 2i·Δ_ab, a hop C_aZ_b → I_aC_b by −2i·t_ab, the letter moving to b; an
    /// arrow takes I_k to Z_k with weight 2δ_k. A walk back to its classes gives its arrow weights times 2·Re(z) per cycle of
    /// the letters' permutation, z the product of the cycle's multipliers.</summary>
    public static BigInteger ClassWalkCubic(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> arrows)
    {
        if (bonds is null) throw new ArgumentNullException(nameof(bonds));
        if (fields is null) throw new ArgumentNullException(nameof(fields));
        if (arrows is null) throw new ArgumentNullException(nameof(arrows));
        if (n < 1 || n > 7) throw new ArgumentOutOfRangeException(nameof(n), n, "1..7 sites");
        if (fields.Count != n || arrows.Count != n) throw new ArgumentException($"{n} fields and {n} arrows expected");
        var t = FluxAreaFifthMomentClaim.HopAmplitudes(n, bonds);
        var delta = new BigInteger[n, n];
        foreach (var b in bonds)
        {
            delta[b.A, b.B] += b.Delta;
            delta[b.B, b.A] += b.Delta;
        }
        var twoI = new GaussianInteger(0, 2);
        var minusTwoI = new GaussianInteger(0, -2);
        // steps: kind 0 an arrow at A, 1 the field at A, 2 a ZZ letter (the letter at A, Z at B), 3 a hop A → B
        var steps = new List<(int Kind, int A, int B, GaussianInteger M)>();
        for (int k = 0; k < n; k++) steps.Add((0, k, -1, GaussianInteger.Zero));
        for (int l = 0; l < n; l++) if (fields[l] != 0) steps.Add((1, l, -1, twoI * new GaussianInteger(fields[l], 0)));
        for (int a = 0; a < n; a++)
            for (int b = 0; b < n; b++)
            {
                if (a == b) continue;
                if (!delta[a, b].IsZero) steps.Add((2, a, b, twoI * new GaussianInteger(delta[a, b], 0)));
                if (t[a, b] != GaussianInteger.Zero) steps.Add((3, a, b, minusTwoI * t[a, b]));
            }
        const int I = -1, Zc = -2;
        var total = BigInteger.Zero;
        int configs = 1;
        for (int k = 0; k < n; k++) configs *= 3;
        for (int code = 0; code < configs; code++)
        {
            var start = new int[n];
            int letters = 0, c = code;
            for (int s = 0; s < n; s++, c /= 3) start[s] = (c % 3) switch { 0 => I, 1 => Zc, _ => letters++ };
            var mult = Enumerable.Repeat(GaussianInteger.One, letters).ToArray();
            Walk((int[])start.Clone(), mult, BigInteger.One, 0, 0, 0);

            void Walk(int[] state, GaussianInteger[] m, BigInteger w, int na, int nf, int nb)
            {
                if (na + nf + nb == 7)
                {
                    if (na != 3 || nf != 1 || nb != 3) return;
                    var perm = new int[letters];
                    for (int s = 0; s < n; s++)
                    {
                        if ((state[s] >= 0) != (start[s] >= 0)) return;
                        if (start[s] < 0) { if (state[s] != start[s]) return; }
                        else perm[start[s]] = state[s];
                    }
                    var seen = new bool[letters];
                    var value = w;
                    for (int q0 = 0; q0 < letters; q0++)
                    {
                        if (seen[q0]) continue;
                        var z = GaussianInteger.One;
                        for (int q = q0; !seen[q]; q = perm[q]) { seen[q] = true; z *= m[q]; }
                        value *= 2 * z.Re;
                    }
                    total += value;
                    return;
                }
                foreach (var e in steps)
                {
                    if (e.Kind == 0 && na < 3 && state[e.A] == I)
                    {
                        var s2 = (int[])state.Clone(); s2[e.A] = Zc;
                        Walk(s2, m, w * 2 * arrows[e.A], na + 1, nf, nb);
                    }
                    else if (e.Kind == 1 && nf < 1 && state[e.A] >= 0)
                    {
                        var m2 = (GaussianInteger[])m.Clone(); m2[state[e.A]] *= e.M;
                        Walk(state, m2, w, na, nf + 1, nb);
                    }
                    else if (e.Kind >= 2 && nb < 3 && state[e.A] >= 0 && state[e.B] == Zc)
                    {
                        var m2 = (GaussianInteger[])m.Clone(); m2[state[e.A]] *= e.M;
                        var s2 = (int[])state.Clone();
                        if (e.Kind == 2) s2[e.B] = I;
                        else { s2[e.B] = state[e.A]; s2[e.A] = I; }
                        Walk(s2, m2, w, na, nf, nb + 1);
                    }
                }
            }
        }
        return 128 * total;
    }

    /// <summary>Theorem 5 (ii): one bond (a, b) with nothing else, the part of Tr((L + c/2)⁷) cubic in the arrows,
    /// 3584·Δ·[Δ²·(h_a·δ_b³ + h_b·δ_a³) + |t|²·δ_aδ_b·(h_a·(δ_a + 2δ_b) + h_b·(δ_b + 2δ_a))].</summary>
    public static BigInteger BondCubic(BigInteger tSquared, BigInteger delta, BigInteger ha, BigInteger hb, BigInteger da, BigInteger db) =>
        3584 * delta * (delta * delta * (ha * db * db * db + hb * da * da * da) + tSquared * da * db * (ha * (da + 2 * db) + hb * (db + 2 * da)));

    /// <summary>The six terms of <see cref="AnyGraphCubic"/>, by the bonds the walks touch, each in the proof's
    /// Tr((L + c/2)⁷).</summary>
    public readonly record struct CubicTerms(BigInteger Bonds, BigInteger TwoBonds, BigInteger Triangles, BigInteger ThreeAtASite,
        BigInteger EndToEnd, BigInteger Disjoint)
    {
        public BigInteger Total => Bonds + TwoBonds + Triangles + ThreeAtASite + EndToEnd + Disjoint;
    }

    /// <summary>Theorem 5 (v): the part of Tr((2L + c)⁷) cubic in the arrows on any graph of these bonds with Z fields (128
    /// times the proof's Tr((L + c/2)⁷)), as a closed form by the bonds its walks touch; no walk is summed.</summary>
    public static BigInteger AnyGraphCubic(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> arrows) =>
        128 * AnyGraphCubicTerms(n, bonds, fields, arrows).Total;

    /// <summary>Theorem 5 (v) term by term: Σ_bonds 4^(N−2)·B_ab (<see cref="BondCubic"/>); Σ_{two bonds at l} 4^(N−3)·U_l(a, b),
    /// (iv)'s cross terms grouped by the two bonds they need; −114688·4^(N−3)·Re(t_ab·t_bc·t_ca)·(h_a + h_b + h_c)·δ_aδ_bδ_c on each
    /// triangle; 1290240·4^(N−4)·h_l·Δ_luΔ_lvΔ_lw·δ_uδ_vδ_w on three ZZ bonds at l; 20·21504·4^(N−4)·Δ_luΔ_uvΔ_vw·(h_l·δ_u²·δ_w +
    /// h_w·δ_v²·δ_l) on three ZZ bonds end to end, (l, u), (u, v), (v, w), counted once; and 35·q₃(a, b) times 4^(N−4)·q₄ of a second
    /// bond or 4^(N−5)·q₄ of two ZZ bonds at a site, with no site in common with (a, b), q₃(a, b) = −96·Δ_ab·(h_a·δ_b + h_b·δ_a) the
    /// third trace's piece and q₄ the fourth trace's (<see cref="FourthBond"/>, <see cref="FourthTwoBonds"/>).</summary>
    public static CubicTerms AnyGraphCubicTerms(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> arrows)
    {
        if (bonds is null) throw new ArgumentNullException(nameof(bonds));
        if (fields is null) throw new ArgumentNullException(nameof(fields));
        if (arrows is null) throw new ArgumentNullException(nameof(arrows));
        if (n < 1 || n > 30) throw new ArgumentOutOfRangeException(nameof(n), n, "1..30 sites");
        if (fields.Count != n || arrows.Count != n) throw new ArgumentException($"{n} fields and {n} arrows expected");
        var t = FluxAreaFifthMomentClaim.HopAmplitudes(n, bonds);
        var dz = new BigInteger[n, n];
        foreach (var b in bonds)
        {
            dz[b.A, b.B] += b.Delta;
            dz[b.B, b.A] += b.Delta;
        }
        BigInteger T2(int a, int b) => t[a, b].Re * t[a, b].Re + t[a, b].Im * t[a, b].Im;
        bool Linked(int a, int b) => a != b && (t[a, b] != GaussianInteger.Zero || !dz[a, b].IsZero);
        BigInteger P4(int k) => BigInteger.Pow(4, k);
        BigInteger H(int l) => fields[l];
        BigInteger D(int l) => arrows[l];
        var at = Enumerable.Range(0, n).Select(l => Enumerable.Range(0, n).Where(x => Linked(l, x)).ToArray()).ToArray();
        var edges = new List<(int A, int B)>();
        for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) if (Linked(a, b)) edges.Add((a, b));

        BigInteger bondsPart = 0, two = 0, triangles = 0, three = 0, lines = 0, apart = 0;
        foreach (var (a, b) in edges)
            bondsPart += P4(n - 2) * BondCubic(T2(a, b), dz[a, b], H(a), H(b), D(a), D(b));
        for (int l = 0; l < n; l++)
            for (int i = 0; i < at[l].Length; i++)
                for (int j = i + 1; j < at[l].Length; j++)
                {
                    int a = at[l][i], b = at[l][j];
                    var atL = H(l) * (3 * (T2(l, a) * dz[l, b] + T2(l, b) * dz[l, a]) * D(l) * D(a) * D(b)
                                      + 5 * dz[l, a] * dz[l, b] * D(a) * D(b) * (dz[l, a] * D(a) + dz[l, b] * D(b)));
                    BigInteger AtLeaf(int x, int y) => H(x) * (2 * T2(x, l) * dz[l, y] * D(x) * D(l) * D(y)
                        + T2(l, y) * dz[x, l] * D(l) * D(l) * D(y) + dz[l, y] * dz[l, y] * dz[x, l] * D(l) * D(l) * D(l));
                    two += P4(n - 3) * 21504 * (atL + AtLeaf(a, b) + AtLeaf(b, a));
                }
        for (int a = 0; a < n; a++)
            for (int b = a + 1; b < n; b++)
                for (int c = b + 1; c < n; c++)
                {
                    var re = (t[a, b] * t[b, c] * t[c, a]).Re;
                    triangles -= P4(n - 3) * 114688 * re * (H(a) + H(b) + H(c)) * D(a) * D(b) * D(c);
                }
        for (int l = 0; l < n; l++)
            for (int i = 0; i < at[l].Length; i++)
                for (int j = i + 1; j < at[l].Length; j++)
                    for (int k = j + 1; k < at[l].Length; k++)
                    {
                        int u = at[l][i], v = at[l][j], w = at[l][k];
                        three += P4(n - 4) * 1290240 * H(l) * dz[l, u] * dz[l, v] * dz[l, w] * D(u) * D(v) * D(w);
                    }
        for (int l = 0; l < n; l++)
            foreach (var k in at[l])
                foreach (var m in at[k])
                    foreach (var j in at[m])
                    {
                        if (m == l || j == l || j == k || l > j) continue;
                        lines += P4(n - 4) * 20 * 21504 * dz[l, k] * dz[k, m] * dz[m, j]
                                 * (H(l) * D(k) * D(k) * D(j) + H(j) * D(m) * D(m) * D(l));
                    }
        var fourth = new List<(int[] Sites, BigInteger Value)>();
        foreach (var (a, b) in edges) fourth.Add((new[] { a, b }, FourthBond(T2(a, b), dz[a, b], D(a), D(b))));
        for (int l = 0; l < n; l++)
            for (int i = 0; i < at[l].Length; i++)
                for (int j = i + 1; j < at[l].Length; j++)
                {
                    int u = at[l][i], v = at[l][j];
                    fourth.Add((new[] { l, u, v }, FourthTwoBonds(dz[l, u], dz[l, v], D(u), D(v))));
                }
        foreach (var (a, b) in edges)
        {
            var q3 = -96 * dz[a, b] * (H(a) * D(b) + H(b) * D(a));
            foreach (var (sites, q4) in fourth)
                if (!sites.Contains(a) && !sites.Contains(b))
                    apart += 35 * q3 * q4 * P4(n - 2 - sites.Length);
        }
        return new CubicTerms(bondsPart, two, triangles, three, lines, apart);
    }

    /// <summary>Theorem 5 (v): the part of Tr((L + c/2)⁴) quadratic in the arrows on the bond (a, b) alone, at N = 2,
    /// −128·|t|²·δ_aδ_b − 64·Δ²·(δ_a² + δ_b²); no field enters it.</summary>
    public static BigInteger FourthBond(BigInteger tSquared, BigInteger delta, BigInteger da, BigInteger db) =>
        -128 * tSquared * da * db - 64 * delta * delta * (da * da + db * db);

    /// <summary>The part of Tr((L + c/2)⁴) quadratic in the arrows that needs both ZZ bonds (l, u) and (l, v) at l, beyond <see cref="FourthBond"/> on each:
    /// −768·Δ_luΔ_lv·δ_uδ_v, at N = 3.</summary>
    public static BigInteger FourthTwoBonds(BigInteger deltaLu, BigInteger deltaLv, BigInteger du, BigInteger dv) =>
        -768 * deltaLu * deltaLv * du * dv;

    /// <summary>Theorem 5 (v): the part of Tr((L + c/2)⁴) quadratic in the arrows on any graph of these bonds, at any Z fields,
    /// Σ_bonds 4^(N−2)·<see cref="FourthBond"/> + Σ_{two ZZ bonds at l} 4^(N−3)·<see cref="FourthTwoBonds"/>.</summary>
    public static BigInteger FourthArrowQuadratic(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> arrows)
    {
        if (bonds is null) throw new ArgumentNullException(nameof(bonds));
        if (arrows is null) throw new ArgumentNullException(nameof(arrows));
        if (n < 1 || n > 30) throw new ArgumentOutOfRangeException(nameof(n), n, "1..30 sites");
        if (arrows.Count != n) throw new ArgumentException($"{n} arrows expected", nameof(arrows));
        var t = FluxAreaFifthMomentClaim.HopAmplitudes(n, bonds);
        var dz = new BigInteger[n, n];
        foreach (var b in bonds)
        {
            dz[b.A, b.B] += b.Delta;
            dz[b.B, b.A] += b.Delta;
        }
        BigInteger total = 0;
        for (int a = 0; a < n; a++)
            for (int b = a + 1; b < n; b++)
                total += BigInteger.Pow(4, n - 2) * FourthBond(t[a, b].Re * t[a, b].Re + t[a, b].Im * t[a, b].Im, dz[a, b], arrows[a], arrows[b]);
        for (int l = 0; l < n; l++)
            for (int u = 0; u < n; u++)
                for (int v = u + 1; v < n; v++)
                    if (u != l && v != l)
                        total += BigInteger.Pow(4, n - 3) * FourthTwoBonds(dz[l, u], dz[l, v], arrows[u], arrows[v]);
        return total;
    }

    /// <summary>The touch rule at one site (the proof's §3), on the time circle of its §2 at τ = 1: the
    /// loop's two hops at the site stand at the positions 0 and <paramref name="w"/>, <paramref name="ketHops"/> of them on
    /// the ket and <paramref name="braHops"/> on the bra. Returned, each against the site's leading term: the height's part in
    /// s², and a hopping bond walked there and back to a site off the triangle with its two hops on the ket or on the bra, the
    /// far site's ½ included (its trace 2 of 4). With no hop of the loop all three are ¼. With both on one side the height
    /// and the bond on that side are (w² + (1 − w)²)/4, a quarter of the squared lengths of the two stretches, and the other
    /// side gives ¼. With one on each side the site jumps: the height is (w³ + (1 − w)³)/6 (Λ³ = s²·Λ, on average 1/12),
    /// and each side of the bond 1/6 at every w, the jump standing uniformly on the circle as the second change of each
    /// side. Times 12, the unit of Theorem 1's form: the heights count 1, 2 and 3 on average at a site that jumps, the third
    /// corner and a site off the triangle, a side of the bond on average 2 where the loop changes the state and 3 where it
    /// leaves it alone, so a hopping bond hanging at a site counts minus the sum of the height there and 3. Where the site
    /// jumps, its leading term is the rate of the jump it needs, taken here as not zero.</summary>
    public static (BigRational Height, BigRational Ket, BigRational Bra) TouchAtOneSite(int ketHops, int braHops, BigRational w)
    {
        var quarter = new BigRational(1, 4);
        var changed = (w * w + (1 - w) * (1 - w)) * quarter;
        return (ketHops, braHops) switch
        {
            (0, 0) => (quarter, quarter, quarter),
            (2, 0) => (changed, changed, quarter),
            (0, 2) => (changed, quarter, changed),
            (1, 1) => ((w * w * w + (1 - w) * (1 - w) * (1 - w)) / 6, new BigRational(1, 6), new BigRational(1, 6)),
            _ => throw new ArgumentException("the loop puts two hops at a site of the triangle, both on the ket, both on the bra or one on each, and none at a site off it"),
        };
    }

    /// <summary>A ZZ bond Δ·Z_m·Z_q hanging at the site, at the same place on the time circle as <see cref="TouchAtOneSite"/>:
    /// its two terms on the ket and on the bra, each against the site's leading term and per a² = (2Δ)². A ZZ term changes no
    /// state and reads on its side the sign z = ±1 of each state it meets (on the cells); at q, whose states nothing changes,
    /// the two terms on different sides give z of q's ket state times z of its bra state, nothing over q's four cells, and on one side z² = 1, 4 of 4. On that
    /// side they carry (∓iΔ)² = −a²/4 and at the site the integral of z·z over their two ordered positions, ½·(∮z)², so
    /// (∮z)²/8: ⅛ on a side the loop leaves alone, (2w − 1)²/8 on one it changes at 0 and w, and 1/24 on each side where the
    /// site jumps (the jump uniform on the circle as the second change, (2u − 1)² averaging ⅓). With at most two stretches on a
    /// side, adding to 1, 2·(ℓ₁² + ℓ₂²) − (ℓ₁ − ℓ₂)² = 1, so each side is <see cref="TouchAtOneSite"/>'s less ⅛: times 12 a ZZ bond
    /// hanging at a site counts minus the height there (on average where the site jumps), where the hopping bond counts minus
    /// the height and 3, and where the site returns to its population its two sides together are the height at every w.</summary>
    public static (BigRational Ket, BigRational Bra) ZzAtOneSite(int ketHops, int braHops, BigRational w)
    {
        var eighth = new BigRational(1, 8);
        var moved = (2 * w - 1) * (2 * w - 1) / 8;
        return (ketHops, braHops) switch
        {
            (0, 0) => (eighth, eighth),
            (2, 0) => (moved, eighth),
            (0, 2) => (eighth, moved),
            (1, 1) => (new BigRational(1, 24), new BigRational(1, 24)),
            _ => throw new ArgumentException("the loop puts two hops at a site of the triangle, both on the ket, both on the bra or one on each, and none at a site off it"),
        };
    }

    /// <summary>A Pauli term g·P_m·Q_q hanging at the site, its letter <paramref name="letter"/> (I, X, Y or Z) at the site, at
    /// the same place on the time circle as <see cref="TouchAtOneSite"/> (docs/proofs/PROOF_TOUCH_RULE_LETTERS.md), in the part
    /// with a height and an arrow at two different sites: its two insertions on the ket and on the bra over their two ordered
    /// positions, each against the site's leading term, per g² with the insertions' factor −g² left out, the far site's
    /// Tr(Q·Q)·Tr(I)/4 = 1 included (whatever Q). The two insertions pass each change of the site's state with
    /// ε(P) = ½(χ_X(P) + χ_Y(P)), the eigenvalue of 𝓗 on the letter (1, 0, 0, −1), since 𝓗 = ½(Ad_X + Ad_Y) and
    /// P·σ^±·P = ε(P)·σ^± + ½(χ_X − χ_Y)·σ^∓, the remainder giving a side with two raises or two lowerings, trace zero. So
    /// ½ on a side the loop leaves alone, ½(w² + (1 − w)²) + ε·w(1 − w) on one it changes at 0 and w, and 1/3 + ε/6 on each
    /// side where the site jumps (the jump uniform on the circle as the side's second change). A hopping bond's side is
    /// (X + Y)/4 and a ZZ bond's Z/4 of these per its squared amplitude, <see cref="TouchAtOneSite"/>'s and
    /// <see cref="ZzAtOneSite"/>'s values, and the letters X and Y less Z give the letter I's ½ at every w.</summary>
    public static (BigRational Ket, BigRational Bra) LetterAtOneSite(char letter, int ketHops, int braHops, BigRational w)
    {
        int eps = letter switch
        {
            'I' => 1,
            'X' or 'Y' => 0,
            'Z' => -1,
            _ => throw new ArgumentException("a letter is I, X, Y or Z"),
        };
        var half = new BigRational(1, 2);
        var moved = half * (w * w + (1 - w) * (1 - w)) + eps * w * (1 - w);
        var jumped = new BigRational(1, 3) + new BigRational(eps, 6);
        return (ketHops, braHops) switch
        {
            (0, 0) => (half, half),
            (2, 0) => (moved, half),
            (0, 2) => (half, moved),
            (1, 1) => (jumped, jumped),
            _ => throw new ArgumentException("the loop puts two hops at a site of the triangle, both on the ket, both on the bra or one on each, and none at a site off it"),
        };
    }

    /// <summary>Theorem 5 (vi): on a graph without hops, Tr((2L + c)^m) = 2^m·Tr((L + c/2)^m) by the Kronecker sum, no generator.
    /// On the span of the products with |0⟩⟨1| (ξ_a = +1) or |1⟩⟨0| (ξ_a = −1) at the sites a of a set 𝒞 and I or Z at every
    /// other site, 2L + c is −4i·Σ_{a∈𝒞} h_a·ξ_a plus, on each other site b, 2Λ_b = [[γ↓_b + γ↑_b, −2i·χ_b], [2(γ↓_b − γ↑_b) − 2i·χ_b,
    /// −(γ↓_b + γ↑_b)]] on its letters I and Z (columns the images), χ_b = 2·Σ_{a∈𝒞} Δ_ab·ξ_a; commuting terms on separate
    /// sites, so the traces of the powers combine binomially. Throws on a bond with a hop.</summary>
    public static BigInteger HopFreeTrace(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> cool,
        IReadOnlyList<long> heat, int m)
    {
        var dz = HopFreeCouplings(n, bonds, fields);
        CheckRates(n, cool, heat);
        if (m < 0 || m > 40) throw new ArgumentOutOfRangeException(nameof(m), m, "0..40");
        var binom = new BigInteger[m + 1, m + 1];
        for (int j = 0; j <= m; j++)
        {
            binom[j, 0] = binom[j, j] = 1;
            for (int i = 1; i < j; i++) binom[j, i] = binom[j - 1, i - 1] + binom[j - 1, i];
        }
        var total = GaussianInteger.Zero;
        foreach (var code in Assignments(n))
        {
            BigInteger phase = 0;
            for (int a = 0; a < n; a++) if (code[a] != 0) phase += fields[a] * code[a];
            var kappa = new GaussianInteger(0, -4 * phase);
            var seq = new GaussianInteger[m + 1];
            seq[0] = GaussianInteger.One;
            for (int j = 1; j <= m; j++) seq[j] = seq[j - 1] * kappa;
            for (int b = 0; b < n; b++)
            {
                if (code[b] != 0) continue;
                BigInteger shift = 0;
                for (int a = 0; a < n; a++) if (code[a] != 0) shift += dz[a, b] * code[a];
                var off = new GaussianInteger(0, -4 * shift);
                var s = new GaussianInteger(cool[b] + heat[b], 0);
                var arrow = new GaussianInteger(2 * (cool[b] - heat[b]), 0);
                var mb = new[,] { { s, off }, { arrow + off, -s } };
                var tr = new GaussianInteger[m + 1];
                var p = new[,] { { GaussianInteger.One, GaussianInteger.Zero }, { GaussianInteger.Zero, GaussianInteger.One } };
                tr[0] = 2;
                for (int j = 1; j <= m; j++)
                {
                    p = new[,]
                    {
                        { p[0, 0] * mb[0, 0] + p[0, 1] * mb[1, 0], p[0, 0] * mb[0, 1] + p[0, 1] * mb[1, 1] },
                        { p[1, 0] * mb[0, 0] + p[1, 1] * mb[1, 0], p[1, 0] * mb[0, 1] + p[1, 1] * mb[1, 1] },
                    };
                    tr[j] = p[0, 0] + p[1, 1];
                }
                var next = new GaussianInteger[m + 1];
                for (int j = 0; j <= m; j++)
                {
                    var x = GaussianInteger.Zero;
                    for (int i = 0; i <= j; i++) x += new GaussianInteger(binom[j, i], 0) * seq[i] * tr[j - i];
                    next[j] = x;
                }
                seq = next;
            }
            total += seq[m];
        }
        if (!total.Im.IsZero) throw new InvalidOperationException("Tr((2L + c)^m) not real");
        return total.Re;
    }

    /// <summary>Theorem 5 (vi): T(m, k), the part of Tr((L + c/2)^m) of degree k = ⌊m/2⌋ in the arrows on a graph without hops,
    /// m!·(−2i)^(m−k)·2^(N+k)·Σ_𝒞 E_ξ[(Σ_{a∈𝒞} h_a·ξ_a)^(m−2k)·Σ_n Π_{b∉𝒞} δ_b^(n_b)·(Σ_{a∈𝒞} Δ_ab·ξ_a)^(n_b)/(2n_b)!], m − 2k fields
    /// (0 or 1), E_ξ the mean over the signs, the rounds n_b ≥ 0 with Σ n_b = k; zero when m − k is odd (m ≡ 1, 2 mod 4).
    /// In the code r is k and nf is m − 2k. At m = 7 it is
    /// <see cref="AnyGraphCubicTerms"/>' total without hops, at m = 4 <see cref="FourthArrowQuadratic"/>. Throws on a bond with a hop.</summary>
    public static BigInteger HopFreeArrowTop(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> fields, IReadOnlyList<long> arrows, int m)
    {
        var dz = HopFreeCouplings(n, bonds, fields);
        if (arrows is null) throw new ArgumentNullException(nameof(arrows));
        if (arrows.Count != n) throw new ArgumentException($"{n} arrows expected", nameof(arrows));
        if (m < 1 || m > 40) throw new ArgumentOutOfRangeException(nameof(m), m, "1..40");
        int r = m / 2, nf = m - 2 * r;
        if ((r + nf) % 2 == 1) return BigInteger.Zero;
        var fact = new BigInteger[m + 1];
        fact[0] = 1;
        for (int j = 1; j <= m; j++) fact[j] = fact[j - 1] * j;
        BigInteger sum = 0;
        foreach (var code in Assignments(n))
        {
            BigInteger f = 1;
            if (nf == 1)
            {
                f = 0;
                for (int a = 0; a < n; a++) if (code[a] != 0) f += fields[a] * code[a];
                if (f.IsZero) continue;
            }
            var pop = Enumerable.Range(0, n).Where(b => code[b] == 0).ToArray();
            var x = pop.Select(b =>
            {
                BigInteger c = 0;
                for (int a = 0; a < n; a++) if (code[a] != 0) c += dz[a, b] * code[a];
                return arrows[b] * c;
            }).ToArray();
            // Σ over the rounds n_b with Σ n_b = r of Π x_b^(n_b) · m!/Π (2n_b)!
            BigInteger Walk(int i, int left, BigInteger prod, BigInteger den)
            {
                if (i == pop.Length) return left == 0 ? prod * (fact[m] / den) : BigInteger.Zero;
                BigInteger acc = 0, pw = 1;
                for (int k = 0; k <= left; k++)
                {
                    acc += Walk(i + 1, left - k, prod * pw, den * fact[2 * k]);
                    pw *= x[i];
                }
                return acc;
            }
            sum += BigInteger.Pow(2, pop.Length) * f * Walk(0, r, 1, 1);
        }
        var sign = ((r + nf) / 2) % 2 == 0 ? 1 : -1;
        return sign * BigInteger.Pow(4, (r + nf) / 2) * BigInteger.Pow(2, r) * sum;
    }

    /// <summary>Each site in a population letter (0) or a coherence letter with its sign (+1, −1): the 3^N sets of cells.</summary>
    private static IEnumerable<int[]> Assignments(int n)
    {
        var code = new int[n];
        long count = 1;
        for (int l = 0; l < n; l++) count *= 3;
        for (long k = 0; k < count; k++)
        {
            long x = k;
            for (int l = 0; l < n; l++)
            {
                code[l] = (int)(x % 3) switch { 0 => 0, 1 => 1, _ => -1 };
                x /= 3;
            }
            yield return code;
        }
    }

    private static BigInteger[,] HopFreeCouplings(int n, IReadOnlyList<Bond> bonds, IReadOnlyList<long> fields)
    {
        if (bonds is null) throw new ArgumentNullException(nameof(bonds));
        if (fields is null) throw new ArgumentNullException(nameof(fields));
        if (n < 1 || n > 12) throw new ArgumentOutOfRangeException(nameof(n), n, "1..12 sites (3^N sets of cells)");
        if (fields.Count != n) throw new ArgumentException($"{n} fields expected", nameof(fields));
        if (bonds.Any(b => b.J != 0 || b.D != 0))
            throw new ArgumentException("the Kronecker sum needs a graph without hops: a hop moves a coherence letter between sites", nameof(bonds));
        var dz = new BigInteger[n, n];
        foreach (var b in bonds)
        {
            dz[b.A, b.B] += b.Delta;
            dz[b.B, b.A] += b.Delta;
        }
        return dz;
    }

    /// <summary>The frame of Theorem 4 (c): without ZZ, the part of Im Tr(L_d⁶) cubic in the arrows on the
    /// coherence order d = p − q is Re(t₀₁t₁₂t₂₀)·δ₀δ₁δ₂ times this constant (10752, 768 and 0 at d = 1, 2, 3, opposite at
    /// −d), L_d the centred generator L + c/2 on that order, at every profile of fields.</summary>
    public static BigInteger FrameSixthConstant(int d) => d switch { 1 => 10752, -1 => -10752, 2 => 768, -2 => -768, _ => 0 };

    internal static void CheckRates(int n, IReadOnlyList<long> cool, IReadOnlyList<long> heat)
    {
        if (cool is null) throw new ArgumentNullException(nameof(cool));
        if (heat is null) throw new ArgumentNullException(nameof(heat));
        if (cool.Count != n) throw new ArgumentException($"{cool.Count} cooling rates for {n} sites", nameof(cool));
        if (heat.Count != n) throw new ArgumentException($"{heat.Count} heating rates for {n} sites", nameof(heat));
    }

    public SeventhMomentDegreeFourClaim(FluxAreaFifthMomentClaim fifth, TransportSeventhMomentClaim degreeTwo)
        : base("Under cooling and heating alone, for bonds J(XX + YY) + D(XY − YX) + Δ·ZZ on any graph without fields, the part of " +
               "Tr((L + c/2)⁷) of degree four in the rates is Σ_triangles 4^N·Im(loop)·Σ_cyc ω_{l,l+1}·(630·|s|² − 420·(s_l² + s_{l+1}²) − 210·s_{l+2}²), " +
               "13440·Im·Σ_cyc ω_{l,l+1}·(s_l² + s_{l+1}² + 2·s_{l+2}²) on the triangle; with the part of degree two the whole seventh trace",
               Tier.Tier1Derived,
               "docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE.md (Theorem 1), docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_PAIRING.md (Theorem 2), docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE_FIELDS.md (Theorems 4 and 5); docs/ANALYTICAL_FORMULAS.md (F137)")
    {
        Fifth = fifth ?? throw new ArgumentNullException(nameof(fifth));
        DegreeTwo = degreeTwo ?? throw new ArgumentNullException(nameof(degreeTwo));
    }

    public override string DisplayName =>
        "Thermal seventh moment at fourth order in the rates: a sum over the triangles, the whole seventh trace closed";

    public override string Summary =>
        "cooling γ↓_l and heating γ↑_l on every site, H hopping J + iD with ZZ on any graph, no fields: the part of Tr((L + c/2)⁷) of degree " +
        "four is Σ_triangles 4^N·Im(loop)·Σ_cyc ω_{l,l+1}·(630·|s|² − 420·(s_l² + s_{l+1}²) − 210·s_{l+2}²), s the heights, ω the areas two rate " +
        "points span with the origin, twice; with the part of degree two the whole seventh trace from the bonds and the rates " +
        "(Tier 1 derived; live witness: inspect --root seventhfour).";

    protected override IEnumerable<IInspectable> ExtraChildren
    {
        get
        {
            yield return new InspectableNode("the derivation",
                summary: "only the loop: a turn about Z per site commutes with loss and gain, so at three factors of H the part is Im(loop) times one " +
                         "polynomial in the rates, the same for every triangle (the flux-even products drop by F137's loss and gain exchanged), " +
                         "evaluated by an exact fit and by hand on a time circle with the hops on it (each site a two-state process on the arc where its ket and bra agree, the two " +
                         "that jump read ω's area, the weights 1 and 2 in the ratio of two averages over the hops' positions); as walks on the Pauli letters (the arrow I → Z once, three hops, the heights h₃ of the visited " +
                         "strings) the other sites add one constant w to every height, h₃(x + w) = h₃ + 6w·h₂ + 15w²·h₁ + 20w³, and over their " +
                         "letters only 21·(s_q²/2)·Tr₅ is left, the product, nothing connected");
            yield return new InspectableNode("the product and the touch rule",
                summary: "κ₇ = μ₇ − 21·μ₅·μ₂ with μ₂'s rate part |s|²/2 and μ₅ = 60·Im·Σω: the connected part is −26880·4^(N−3)·Im·Σ_cyc ω_{l,l+1}·(s_l² + " +
                         "s_{l+1}² + ½·s_{l+2}²); read beside Theorem B a squared height counts like minus the squared amplitude of a bond at that site " +
                         "(|2t|² or (2Δ)²), once at a pair's two sites and half at the opposite corner, except the pair's own edge, ZZ on the triangle's " +
                         "edges and, past the triangle, the borrowed triangles and the rings of four and five; on the time circle a hop changes a site's state " +
                         "on the ket or on the bra and a jump both, the bond's two hops fall inside one stretch between the changes the loop's hops and the jumps make, " +
                         "so the rule is derived for the heights and " +
                         "the hopping bonds hanging at the triangle (a side the loop leaves alone counts 3, one it changes 2 on average, the heights 1, 2, 3 on average: the bond minus the height's count and 3 per a², " +
                         "against the height's count per s², the product 3 and −6; TouchAtOneSite at one site, the averages and the bonds' totals in the gate's row (O)); " +
                         "a ZZ term changes no state and reads on its side the sign z of each state; at the far site its two terms on different sides add to zero, so they sit on one side and give (∮z)²/8 of −a² there, " +
                         "a hopping bond's fraction less ⅛ on every side (3/2 in the unit; one stretch or two, adding to 1), minus the height's count per a² against the product's −3 (ZzAtOneSite), " +
                         "and two different ZZ bonds, not both on the edges, leave a single Z at a site off the triangle or one that jumps, where in the part with ω it adds to zero: derived too; " +
                         "the terms of the part s_l·δ_k, l ≠ k, their jumps split into σ^± parts, are a ket trace times a bra trace, each side's hops a walk between l and k " +
                         "with closed walks beside it, with the loop alone the transport proof's direct hop and its detour; on the triangle's edges, where the touch rule's " +
                         "count does not apply, sorted by the sides they give the triangle's counts of the transport proof's §5 and §6, hopping and ZZ (PROOF_TOUCH_RULE_EDGES); " +
                         "the hanging bonds of both kinds through their Pauli terms' letters at the site (LetterAtOneSite, PROOF_TOUCH_RULE_LETTERS): a letter's two insertions pass a change of the site's state with ε = ½(χ_X + χ_Y), " +
                         "so a term's squared amplitude is twice its coefficient squared times k_X + k_Y of its letter");
            yield return new InspectableNode("a line of rate points",
                summary: "on the triangle, on γ↑ = e + m·γ↓ the whole Tr((L + c/2)⁷) is −e·[3360·Im·(1 + m)²·V(γ↓) + 10752·⟨γ↓, b⟩], b the flow of β; " +
                         "on γ↓ = e it is e·[3360·Im·V(γ↑) + 10752·⟨γ↑, b⟩]; the shear δ → δ + ν·s takes a line to one arrow, the form of a temperature " +
                         "gradient as polynomials (the sheared rates need not be a bath's), and does not keep the ninth trace: " +
                         "F137's 430080 is 13440·γ⁴·V(n̄) on the unit triangle, the transport proof's 322560 is the line form at ⟨γ↓, b⟩ = 0");
            yield return new InspectableNode("with Z fields (Theorem 4)",
                summary: "F137's three maps carry the fields along ((H̄, F; −s, δ), (H̄, −F; s, −δ), (−H̄, −F; s, δ)), so a word with k arrows, e " +
                         "heights, a XX + YY letters, b DM letters, z ZZ and f fields has e + b, k + b + f and a + z + f even, and k ≡ m: odd traces " +
                         "stay odd in the arrows, the fifth linear in them; a hop letter moves the letters at both its sites between {I, Z} and {X, Y}, nothing else does, so closed " +
                         "walks meet every site with an even number of hop letters, which keeps every field out of the parts of degree four and six; " +
                         "on the triangle without ZZ the part of the seventh trace cubic in the arrows is −114688·Re(t₀₁t₁₂t₂₀)·(h₀ + h₁ + h₂)·δ₀δ₁δ₂, of degree " +
                         "three in the rates, seeing only the mean field, so zero in the rotating frame of mean field zero (a uniform field is 2iκd on the " +
                         "coherence order d); the fields also add parts of odd degree and change the part of degree two");
            yield return new InspectableNode("with ZZ and fields (Theorem 5)",
                summary: "the part of the seventh trace cubic in the arrows is a sum over walks of seven steps on the classes I, Z and C of the sites " +
                         "(three arrows, one field, three lowering letters of the bonds), a coherence letter a complex number that the field, a ZZ letter " +
                         "and a hop multiply by 2ih, 2iΔ and −2it, 2·Re per cycle of the letters (ClassWalkCubic, no generator); one bond gives " +
                         "3584·Δ·[Δ²·(h_a·δ_b³ + h_b·δ_a³) + |t|²·δ_aδ_b·(h_a·(δ_a + 2δ_b) + h_b·(δ_b + 2δ_a))] (BondCubic), and with ZZ the " +
                         "fields enter one by one, not through their mean alone; on any graph it is closed by the bonds the walks touch, a bond, two " +
                         "bonds at a site, a triangle, three ZZ bonds at a site (1290240) or end to end (20·21504), and 35 times the third trace's piece " +
                         "−96·Δ·(h_a·δ_b + h_b·δ_a) times the fourth trace's part quadratic in the arrows (−128·|t|²·δ_aδ_b − 64·Δ²·(δ_a² + δ_b²) " +
                         "on a bond, −768·Δ_luΔ_lv·δ_uδ_v more on two ZZ bonds at l) on clusters with no site in common (AnyGraphCubic); " +
                         "every term but the loop is odd in Δ (three ZZ letters, one or none by the walk rule; the third map, (H, F) to (−H̄, −F), " +
                         "gives it too); without hops every site keeps its coherence order, and once the coherence sites and their signs are fixed the " +
                         "generator is a constant plus one 2 × 2 Λ_b for each other site, the sodium pages' Kronecker sum, so every centred trace is " +
                         "closed (HopFreeTrace), even in each height, and its part of top degree k = ⌊m/2⌋ in the arrows is T(m, k), zero at " +
                         "m ≡ 1, 2 mod 4 (HopFreeArrowTop); at m = 7 that is the form without hops, each constant read off one Taylor coefficient of a product of cosh's");
            yield return new InspectableNode("what this does not say",
                summary: "on the triangle's edges, with the terms sorted by the circle's two sides (PROOF_TOUCH_RULE_EDGES §6): why on the edge l–k, " +
                         "with one hop on one side and four on the other, the terms other than the transport proof's word with φ₂ give +2 in " +
                         "Theorem B's weights above what the touches add to, beside that word's −4; Theorem B's quadratic form in the Δ on the " +
                         "edges read in words, its values being the transport proof's; why the hopping fractions, sorted by the hops on each side, " +
                         "add by the touches on an edge through j with one hop against four and on the edge l–k with two against three; and the " +
                         "letters there; " +
                         "with a field, dephasing or a bond that does not conserve the excitation number the whole seventh trace is not the two " +
                         "closed forms (a Z field leaves the parts of degree four and six, Theorem 4 (b), and adds parts of odd degree). " +
                         "Whether the spectrum pairs is the equal triangle's claim (EqualTrianglePairingClaim) and open on every other triangle");
        }
    }
}
