using System;
using System.Collections.Generic;
using System.Linq;
using System.Numerics;
using RCPsiSquared.Core.Pauli;

namespace RCPsiSquared.Diagnostics.F87;

/// <summary>A palindrome classifier that reads only the flip-masks of a chain Hamiltonian, the X/Y positions
/// of every word at every window, and asks whether an odd number of them adds to zero over GF(2). It builds
/// neither the 2^N Hamiltonian nor the 4^N Liouvillian.
///
/// <para><b>Scope.</b> Every word has one parity of #(Y+Z) (bit_b, one Klein cell) and some word flips. Where
/// that parity is even, X^⊗N commutes with every word and reverses every Z_l, so the spectrum pairs whatever
/// the masks are: XXI+XIX has the odd relation {0,1} ⊕ {1,2} ⊕ {0,2} = 0 and pairs. Where it is odd, X^⊗N
/// reverses H, and the spectrum pairs exactly when beside it a K = diag(±1) with K H K = −H exists, the
/// 2-colouring of Theorem 2 of the complement connection. There every word has to flip: a word of Z's alone
/// (ZZZ beside XXZ, IZ beside XY) stands on the diagonal of H, which no K reverses and no mask shows. All other
/// sets are <see cref="Verdict.OutOfScope"/>, mixed parities among them, where the masks do not fix the verdict
/// (XX+YY is truly, XX+YY+XY hard from N = 3 on, on the same masks).</para>
///
/// <para><b>Soft is exact, Hard is a proxy.</b> Without an odd relation the K exists, on any lattice the masks
/// are placed on, at any N and any rates. With one there is none as long as no words that land on one mask
/// cancel on some bitstring; on the chain that makes Hard exact for two words at any nonzero coefficients.
/// Where words do cancel Hard can be wrong: XY+YX+XIY+YIX on the chain and XY+YX on a triangle both pair.
/// <see cref="PalindromeSoftCertifier.ComplementConnectionAtN"/> decides such a set on the chain at one N.</para>
///
/// <para><b>Long chains.</b> The verdict stops changing at 2k − 1 sites, k the length of the longest word, so
/// <see cref="FlipMasks"/> places on no more. A mask is a polynomial over GF(2) and a shift by one site
/// multiplies it by x. If 1 + x divides every mask equally often, dividing by that power and setting x = 1
/// reads 1 on every shift, so no odd number of them adds to zero at any N. If it divides p₁ and p₂ differently
/// often, then (p₂/g)·p₁ = (p₁/g)·p₂ with g = gcd(p₁, p₂) is an odd relation, and 2k − 1 sites hold it.</para>
///
/// <para>Anchors: PROOF_F103 §7.1 and §7.10, simulations/f87_door2_lattice_frustration.py,
/// simulations/f87_door2a_frustration_vs_kbody.py.</para></summary>
public static class PalindromeMaskClassifier
{
    /// <summary>Soft (the spectrum pairs: soft or truly), Hard (it does not), or OutOfScope (the flip-mask set
    /// does not determine the verdict).</summary>
    public enum Verdict { Soft, Hard, OutOfScope }

    /// <summary>The distinct nonzero flip-masks of the terms placed at every window of an N-site chain, bit l
    /// for site l, on its first 2k − 1 sites where it is longer (k the longest word): the chain of any greater
    /// length has the same answer to <see cref="MaskSetIsBipartite"/>.</summary>
    public static HashSet<BigInteger> FlipMasks(IReadOnlyList<PauliTerm> terms, int n)
    {
        int longest = terms.Count == 0 ? 0 : terms.Max(t => t.Letters.Count);
        int sites = Math.Min(n, Math.Max(2 * longest - 1, 1));
        var masks = new HashSet<BigInteger>();
        foreach (var t in terms)
        {
            var window = BigInteger.Zero;
            for (int p = 0; p < t.Letters.Count; p++)
                if (t.Letters[p] is PauliLetter.X or PauliLetter.Y) window |= BigInteger.One << p;
            if (window.IsZero) continue;
            for (int w = 0; w + t.Letters.Count <= sites; w++) masks.Add(window << w);
        }
        return masks;
    }

    /// <summary>True iff all terms share the same bit_b = #(Y+Z) mod 2 parity (a single Klein cell).</summary>
    public static bool IsBitBHomogeneous(IReadOnlyList<PauliTerm> terms)
    {
        if (terms.Count == 0) return true;
        int b = terms[0].Pi2Parity;
        for (int i = 1; i < terms.Count; i++)
            if (terms[i].Pi2Parity != b) return false;
        return true;
    }

    /// <summary>True iff a linear φ over GF(2) with φ(m) = 1 for every mask exists (the chiral-K
    /// existence = no odd 𝔽₂-relation among the masks). Gaussian elimination over GF(2) on the rows
    /// [m | 1] (target bit appended in bit 0); a reduction to the bare target (value 1) is 0 = 1,
    /// i.e. an odd relation, i.e. non-bipartite.</summary>
    public static bool MaskSetIsBipartite(IReadOnlyCollection<BigInteger> masks)
    {
        var basis = new List<BigInteger>();
        foreach (var mask in masks)
        {
            var r = (mask << 1) | BigInteger.One;
            foreach (var b in basis) r = BigInteger.Min(r, r ^ b);
            if (r.IsOne) return false;      // 0 = 1: an odd relation
            if (!r.IsZero)
            {
                basis.Add(r);
                basis.Sort((a, c) => c.CompareTo(a));
            }
        }
        return true;
    }

    /// <summary>The verdict on the chain of <paramref name="n"/> sites, as the class summary says. A term with
    /// coefficient zero or a word longer than the chain is not in H and is left out; a complex coefficient
    /// makes H non-Hermitian and reads <see cref="Verdict.OutOfScope"/>; one that is not finite throws.</summary>
    public static Verdict Classify(IReadOnlyList<PauliTerm> terms, int n)
    {
        foreach (var t in terms)
            if (!Complex.IsFinite(t.Coefficient))
                throw new ArgumentException($"{t.Label} has a coefficient that is not finite", nameof(terms));
        var placed = terms.Where(t => t.Coefficient != Complex.Zero && t.Letters.Count <= n).ToList();
        var masks = FlipMasks(placed, n);
        if (masks.Count == 0 || !IsBitBHomogeneous(placed) || placed.Any(t => t.Coefficient.Imaginary != 0))
            return Verdict.OutOfScope;
        if (placed[0].Pi2Parity == 0) return Verdict.Soft;             // X^⊗N commutes with every word: a colouring
        if (placed.Any(t => t.Letters.All(l => l is PauliLetter.I or PauliLetter.Z))) return Verdict.OutOfScope;
        return MaskSetIsBipartite(masks) ? Verdict.Soft : Verdict.Hard;
    }
}
