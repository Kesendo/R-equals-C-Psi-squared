using System.Numerics;
using RCPsiSquared.Core.Inspection;
using RCPsiSquared.Core.Knowledge;
using RCPsiSquared.Core.Numerics;
using Bond = RCPsiSquared.Core.Symmetry.FluxAreaFifthMomentClaim.Bond;

namespace RCPsiSquared.Core.Symmetry;

/// <summary>The seventh centred moment of the generator under cooling and heating at fourth order in the rates, a sum
/// over the triangles of the hopping graph (<c>docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE.md</c>, Theorems 1,
/// 2, 4 and 5; <c>docs/ANALYTICAL_FORMULAS.md</c>, F137, the paragraph that closes the part of degree four). Theorem 4 adds
/// Z fields: the part of degree four does not change, and on the triangle without ZZ the seventh trace gains a part
/// cubic in the arrows (<see cref="FieldCubicCoefficient"/>).
///
/// <para>The setting of <see cref="FluxAreaFifthMomentClaim"/>: N qubits, H = Σ_bonds J(X_aX_b + Y_aY_b) +
/// D(X_aY_b − Y_aX_b) + Δ·Z_aZ_b, cooling σ⁻ at γ↓_l and heating σ⁺ at γ↑_l on site l, no fields (except Theorem 4, <see cref="FieldCubicCoefficient"/>), no dephasing,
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
/// times one polynomial in the rates, the same for every triangle, evaluated by an exact fit; as closed walks on the
/// Pauli letters (one arrow I → Z, three hops, the heights summed as h₃) the sites off a triangle add one constant to
/// every height, and over their letters that leaves the product of the fifth and second traces, nothing connected.</para>
///
/// <para>Live witness: <c>compute/RCPsiSquared.Diagnostics/Foundation/SeventhMomentDegreeFourWitness.cs</c>,
/// <c>inspect --root seventhfour</c>: the part of degree four as the words with four rate letters,
/// 7·Σ over the five necklaces of Tr(A·B^g₁·A·B^g₂·A·B^g₃), with 2L + c = A + B, A the generator at zero rates and B the
/// part linear in the rates, in exact Gaussian integers at N = 3 and 4, beside the proof's gate
/// <c>simulations/seventh_moment_degree_four.py</c> (traces modulo primes, the degrees split by scaling the rates, a
/// fit over all 126 monomials, a walk sum, N up to 5). Parents: <see cref="FluxAreaFifthMomentClaim"/> (μ₅, the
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
               "docs/proofs/PROOF_SEVENTH_TRACE_DEGREE_FOUR_TRIANGLE.md (Theorems 1, 2, 4 and 5); docs/ANALYTICAL_FORMULAS.md (F137)")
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
                         "evaluated by an exact fit; as walks on the Pauli letters (the arrow I → Z once, three hops, the heights h₃ of the visited " +
                         "strings) the other sites add one constant w to every height, h₃(x + w) = h₃ + 6w·h₂ + 15w²·h₁ + 20w³, and over their " +
                         "letters only 21·(s_q²/2)·Tr₅ is left, the product, nothing connected");
            yield return new InspectableNode("the product and the touch rule",
                summary: "κ₇ = μ₇ − 21·μ₅·μ₂ with μ₂'s rate part |s|²/2 and μ₅ = 60·Im·Σω: the connected part is −26880·4^(N−3)·Im·Σ_cyc ω_{l,l+1}·(s_l² + " +
                         "s_{l+1}² + ½·s_{l+2}²); read beside Theorem B a squared height counts like minus the squared amplitude of a bond at that site " +
                         "(|2t|² or (2Δ)²), once at a pair's two sites and half at the opposite corner, except the pair's own edge, ZZ on the triangle's " +
                         "edges and, past the triangle, the borrowed triangles and the rings of four and five; a reading of two closed forms, not derived");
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
                         "fields enter one by one, not through their mean alone");
            yield return new InspectableNode("what this does not say",
                summary: "why the walk classes sum so simply; the touch rule as a " +
                         "derivation; with a field, dephasing or a bond that does not conserve the excitation number the whole seventh trace is not the two " +
                         "closed forms (a Z field leaves the parts of degree four and six, Theorem 4 (b), and adds parts of odd degree); closed forms of the part " +
                         "cubic in the arrows past the triangle, which the walks of Theorem 5 give on any graph. " +
                         "Whether the spectrum pairs is the equal triangle's claim (EqualTrianglePairingClaim) and open on every other triangle");
        }
    }
}
