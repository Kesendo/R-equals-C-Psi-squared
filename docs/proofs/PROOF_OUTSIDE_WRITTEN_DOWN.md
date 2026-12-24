# The outside, written down: a site, the lights it meets, and what can be seen of them from inside

**Date**: 2026-12-24 · **Status**: proven; the numbers from devices are cited, not derived
**Authors**: Thomas Wicht, Claude
**Gate**: [`the_outside_written_down.py`](../../simulations/foundations/the_outside_written_down.py), in exact fractions: sites and lights written out in full, no dissipator in it; its lines A to F go through sections 1 to 7 on examples, and what holds in every case is proved in the text

<!-- STAGE 0 SWEEP RECORD
docs/proofs/INCOMPLETENESS_PROOF.md, §2 Candidate 3, the end of §3, §6 item 0: the question this page answers in part
compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs, noise_origin_after_candidate_two and gamma_is_the_sender_not_the_watching: the question behind it
compute/RCPsiSquared.Core/Symmetry/NoiseOriginExclusionClaim.cs, compute/RCPsiSquared.Diagnostics/Foundation/NoiseOriginExclusionWitness.cs: its typed form
docs/proofs/PROOF_RECORD_PARITY_LAW.md, Proposition 1 (F135; RecordParityLawClaim, RecordLawWitness): traced-out sites average their phase to a cosine
docs/ANALYTICAL_FORMULAS.md, F135, F136 and F166: their closed forms
docs/proofs/PROOF_RECORD_LETTER_LAW.md (F136), docs/GLOSSARY.md rows Record and Held or not: the light on a traced-out site is invisible to the pair
experiments/hardware/RECORD_PARITY_HARDWARE_PREDICTION.md, the watcher-tomograph pair: the reading that tells an undecided partner from a fallen coin, not flown
docs/proofs/TIME_IRREVERSIBILITY_EXCLUSION.md, Step 5: one qubit that stays, Ising bonds, cos 2t
experiments/dynamics/QUANTUM_DARWINISM_POINTER_DOOR.md: a star whose centre comes back in full
experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md, "Against each term": the pairing of a step with a dissipator
docs/THE_ONE_SQUARE.md §9, the rows of the corner shift and of R: section 6 in continuous time, with a field along Z against it
docs/proofs/PROOF_PALINDROME_COMPLEMENT_CONNECTION.md, Theorem 4, and compute/MirrorWorld/Theodolite.cs (ReadSectors): a site whose Z the bonds leave alone is a bit, and a bond to it a field whose sign the bit sets; Theorem (a) here with the lights as those bits
docs/proofs/MIRROR_SYMMETRY_PROOF.md: a field along Z, uniform or not, against the pairing
experiments/spectral/THE_FLOW_BETWEEN_TWO_SINGULARITIES.md, Part B, and experiments/hardware/IBM_CONCENTRATOR_RELOADED.md (fw.Confirmations concentrator_site_contrast_kingston_july2026): turns drawn anew at every step; experiments/hardware/CONCENTRATOR_AB_MECHANISM_TEST.md: rows whose turns know of one another
docs/quantum/DOUBLE_SLIT_TRANSLATED.md §4 and §1, docs/quantum/SCHRODINGERS_CAT_TRANSLATED.md §5, THE_ANOMALY.md: the pattern moves into correlations; V² + D² ≤ 1; sorting, not destruction
docs/THE_BRIDGE_WAS_ALWAYS_OPEN.md: whether the reservoir has a bottom
docs/proofs/PROOF_ABSORPTION_THEOREM.md, the Torino reading (echo against free; fw.Confirmations cpsi_quarter_crossing_torino_feb2026) and §2 (collective light)
experiments/crossing/SINGLET_UNDER_A_SHARED_FIELD.md, experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md (F166): one light for several sites
experiments/hardware/PRICE_PAIR_HARDWARE_PREDICTION.md (fw.Confirmations price_pair_locality_marrakesh_july2026), docs/proofs/PROOF_PRICE_PAIR_OUTER_ZZ_GEOMETRY.md: a neighbour that stays, undecided or decided
experiments/nmr/THE_SHARED_FIELD_IN_A_CRYSTAL.md: many neighbours that stay, a fading Gaussian in time
hypotheses/GAMMA_IS_LIGHT.md: photon shot noise in a readout cavity
hypotheses/PRIMORDIAL_QUBIT.md §9: whether a reading from inside can tell an outside at all
docs/proofs/PROOF_MONOTONICITY_CPSI.md Part 6, simulations/non_markovian_revival.py: one bath qubit in |+⟩, revivals
hypotheses/archive/BETWEEN_MEASUREMENTS_EVIDENCE.md: a source of new light without end, argued
reflections/ON_THE_SENDING_END.md: whether the sender keeps anything
review/EMERGING_QUESTIONS.md, EQ-013: names collision models, and says every simulation must end at a layer with a γ put in
docs/quantum/QUANTUM_JUMP_TRANSLATED.md: a fresh random phase per step
simulations/f69_dicke_landscape.py: 2(1 − Tr ρ²) as the squared concurrence
docs/CAUGHT_ERRORS.md, "a Lindblad dissipator is a coupling to an external Markovian bath"
compute/MirrorWorld/Witness.cs, compute/MirrorWorld/DoubleSlit.cs: the record laws and the slit's visibility, live
Adjacent, joined here: the record laws (F135, F136), Step 5 of TIME_IRREVERSIBILITY_EXCLUSION, the colouring page's step, the May flight, the July null result; none of the five names another
Searched without a hit: docs/WHERE_T_GOES.md, simulations/framework/ beyond its Confirmations, recovered/, docs/proofs/derivations/, docs/neural/
-->

## What this is about

A chain of qubits stands in light. In this repository that light is a number, γ, and a rule: where ket and bra differ at a site, the coherence fades by e^(−2γt). The rule says how fast. It does not say where the faded part goes, because it knows no outside.

Here the outside is written down. The light is taken apart into single lights, each of them one more qubit that comes, meets a site once and goes on. The sites and all their lights together never lose anything. Then one looks at the sites alone.

![Three strips of five circles, the ball of one site seen from above, after zero to four meetings. Top, each time a new light: the dots on the rim spread to both sides, and their mean moves inwards; 0, 25, 44, 58 and 68 percent are missing. Middle, one light that stays: two dots, left and right, and the mean passes through the centre and out the other side; 0, 25, 75, 100 and 75 percent are missing. Bottom, the same light with the site turned over halfway: the two dots run back to the start; 0, 25, 75, 25 and 0 percent are missing.](../../visualizations/outside_written_down_okabe.png)

*One site after zero to four meetings, its ball seen from above. On the rim: where the site is for each way the lights can be read along Z, the bigger the likelier. At the end of the line: their mean, the state of the site alone. The percentage is what this mean has lost of its squared length, 1 at the start. Top, each time a new light; middle, one light that stays; bottom, that light again, with the site turned over after the second meeting (drawn with that turn undone). A light turns the site by 30°. [The script](../../simulations/outside_written_down_picture.py) writes the states out exactly before it draws.*

A light turns the site a little to the left or a little to the right, by less than 90°. Read the light along its Z, and it says which of the two it was; it takes the answer along when it goes. Reading by reading, a site that starts on the surface of its ball stays on it. Without the readings, what is left at the site is the mean of all these places, and the mean of different places on the surface lies inside. That is all this fading is.

What can be seen of the lights from inside? As long as the lights were not joined to the site before, are left alone between their meetings, and nothing else passes from outside to the site, no news of the lights either, exactly one thing: how they fall when they are read like coins. The rule, that every meeting takes its fixed share, however small, and does nothing else, whatever is done to the site in between, then holds exactly when at every meeting the coin is fair, even for someone who knows how it fell at all the others. Lights that have not decided, coins that fell long ago, lights that are joined among themselves and still fall like separate coins: all leave the site in the same state, to the last digit.

What do the lights learn in turn of a site that is left alone between its meetings? At which pole of its ball it stands: a meeting turns the light as well, one way if the site is up and the other way if it is down. How well up and down can be told apart out there is bounded by how far the site's coherence has faded, and the bound is reached if everything out there together started in one pure state. Who out there can tell, the site cannot see: undecided lights can by themselves, fallen coins at most together with what saw them fall.

A fair light that comes back along the same axis does show. One that stays turns the site the same way every time. Turn the site over halfway, do nothing else to it, and everything that had faded is there again: the bottom strip.

And the rule needs a large outside. To keep it exactly for k meetings takes at least k/2 qubits out there, and k if they start in one pure state. Nearly is much cheaper, if each meeting takes only a little; but as long as they all take the same share, an outside of finite size runs out.

That there is such an outside this page does not show. It says what one would be like, and how much of it could be seen.

*Three words. Elsewhere in this repository* light *is γ itself, or the letters X and Y that fade in it ([the glossary](../GLOSSARY.md)); here* a light *is one single qubit that comes by, and γ is what an endless row of them adds up to. The* outside *is everything that is not the chain, as in [the incompleteness proof](INCOMPLETENESS_PROOF.md), whose open question this page moves one step on (section 7); a hand that turns and reads the sites, and knows of the lights only what the sites have shown it, does not belong to it. And* joined *means correlated in any way, entangled or not.*

## 1. One meeting

A site and a light are two qubits, not joined before. They meet for a moment: U = exp(−iθ Z⊗Z). Write f = cos 2θ and s = sin 2θ. The site stands at (x, y, z) in its ball, x + iy being twice its coherence ρ₁₀; the light stands at (a, b, m) in its own, m = ⟨Z⟩. Then

    the site:     x + iy ↦ (f + i m s)·(x + iy),    z stays
    the light:    a + ib ↦ (f + i z s)·(a + ib),    m stays

What the light does to the site, the site does to the light. A light that reads c = ±1 along Z turns the site by 2θc about Z, and f + i m s is the mean of the two turns. Its size is given by |f + i m s|² = 1 − s²(1 − m²), and 1 − m² is the variance of c: the spread of the readings fades the site, and their mean m turns it, as a field along Z would. With m = 0, left as likely as right, only f remains:

    the rule:     x + iy ↦ f·(x + iy),              z stays

Let such lights come at intervals τ, each of them new, not joined to the site, and independent of all the others. The coherence fades as f^(t/τ) = e^(−2γt), with γ = −ln f/(2τ) for f > 0. (A meeting with f < 0 fades by |f| and turns the site by 180° besides.)

As far as one meeting goes, one qubit is enough to stand for any partner that leaves the poles of the site where they are.

**Lemma 1.** A site meets a partner of any size, in a state σ, not joined to it before, by any unitary, and a site at a pole of its ball (z = ±1) stays at that pole. Then z stays for every state of the site, and x + iy is multiplied by one number of size at most 1. Some qubit light does the same.

*Proof.* On the support of σ the condition means U|0⟩|ψ⟩ = |0⟩V₀|ψ⟩ and U|1⟩|ψ⟩ = |1⟩V₁|ψ⟩, with V₀ and V₁ keeping lengths. Tracing out the partner leaves z alone and multiplies x + iy by w = Tr(V₁σV₀†), |w| ≤ 1 by Cauchy–Schwarz. The light with cos 2θ = Re w and m·sin 2θ = Im w does the same. ∎

## 2. What the sites can see of the lights

Now any number of sites in any state, and lights in any joint state ω, not joined to the sites before. In meeting j = 1, …, k one light meets one site at an angle θ_j, with s_j = sin 2θ_j ≠ 0. A light may come again, to the same site or to another. In between, anything may be done to the sites, bonds, turns, readings, by a hand that knows of the lights only what the sites have shown it, and nothing to the lights that moves the Z of any of them; and nothing passes from the outside to the sites except in the meetings. Let c_j = ±1 be what the light of meeting j reads along Z.

**Theorem.**

(a) The sites come out as if the c_j had been drawn before the first meeting, with the probabilities they have in ω, and meeting j then turned its site by 2θ_j c_j about Z.

(b) Everything about these c_j can be read at the sites: for every set S of meetings, the mean of ∏_{j∈S} c_j.

(c) Every meeting is the rule, with f_j = cos 2θ_j, whatever is done in between, exactly when all these means are zero, S not empty. In words: every c_j is a fair coin even for someone who knows all the others.

*Proof.* (a) Nothing in the run moves the Z of a light: the meetings commute with it, and whatever else happens leaves it alone. What leaves Z alone leaves its two answers alone, the projections (1 ± Z)/2, and so commutes with reading them. The sites do not notice whether the lights are read along Z at the end, and a reading that commutes with everything might as well be made at the start. (b) Set the site of meeting j to |+⟩ just before the meeting and read it along Y just after. Given the c_j, these readings are independent of one another and have the means s_j c_j. So the product of the readings over S has the mean ∏_{j∈S} s_j times the mean of ∏_{j∈S} c_j. (c) All the means are zero exactly when all patterns of the c_j are equally likely. Equally likely they are exactly when flipping one c_j never changes the probability of a pattern, and that is the sentence about the coins. Then, whatever came before, meeting j is the mean of its two turns, the rule. The other way round, if every meeting is the rule, a site set to |+⟩ comes out with y = 0 whatever was read before, so the product of the readings over any S has mean zero, and by (b) so has the product of the c_j. ∎

That nothing passes in between is needed for (c). Read a coin before it comes, turn the site by −2θc for what it said, and the meeting only undoes that turn: nothing fades. And two weaker things are easily taken for the condition in (c). One is that every light is fair. A light that comes again is fair too, but it falls each time as it fell the first: four meetings with it give cos 8θ instead of f⁴, and two sites that share a light stand in [a shared field](../../experiments/mirror/THE_MIRROR_UNDER_A_SHARED_FIELD.md). The other is that no two know of each other. Of three lights in (|000⟩ + |011⟩ + |101⟩ + |110⟩)/2 every two fall independently, but the third falls as the product of the other two, and three meetings give f³ − i·s³ instead of f³.

So of the state of the lights they meet the sites see the diagonal along Z, all of it, and nothing else. Undecided lights, each in |+⟩; fallen coins, k of them in the state I/2^k; lights joined among themselves in a graph state (for some of the pairs a factor −1 where both are 1): they share that diagonal, every pattern equally likely, and after any run the sites are in the same state. For a chain of ZZ bonds, where the neighbours stay, the record laws have this already: what fades at a site that is not read is exactly invisible to the pair that is read ([F135](PROOF_RECORD_PARITY_LAW.md), [F136](PROOF_RECORD_LETTER_LAW.md)).

Left and right is one way to tell it. Read along X, an undecided light met once says instead that the site was left alone or turned by 180° about Z, the second with the chance (1 − f)/2. The mean is the same, and the mean is what the site has.

## 3. Four meetings, read two ways

Four meetings at one angle, and the number that x + iy is multiplied by. In the right column the site is turned over (X) after the second meeting and back after the fourth. Where no m is named it is 0, and lights are independent of one another where nothing else is said.

| the lights | free | turned over halfway |
|---|---|---|
| four new ones: undecided, fallen coins, or joined in a graph state | f⁴ | f⁴ |
| four new ones that lean, all with the same m ≠ 0 | (f + i m s)⁴ | (f² + m²s²)² |
| the same with m = 1 | e^(8iθ), a turn | 1 |
| one that stays | cos 8θ | 1 |
| four new ones in a cat state, (\|0000⟩ + \|1111⟩)/√2 | cos 8θ | 1 |
| two that take turns | cos² 4θ | 1 |

In a chain of ZZ bonds a neighbour is a partner that stays. Undecided and left unread, it multiplies x + iy by a cosine, the one of [the record laws](PROOF_RECORD_PARITY_LAW.md) (Proposition 1 there). In a single meeting a light of γ and such a neighbour do the same thing to a site. The difference comes with the next meeting: the neighbour falls as it fell before, a new light falls anew.

A free run alone does not tell new lights from a partner that stays. Three levels that turn the site by 0, φ and −φ, with cos φ = −(1 − f)/2 and the weights (1 + f)/(3 − f), (1 − f)/(3 − f) and (1 − f)/(3 − f), give f after one meeting and f² after two. For k meetings at one f, k + 1 levels are enough (Carathéodory's theorem on trigonometric moments). So a curve that fades exponentially does not by itself speak for a large outside. Turned over halfway, all of it is back: partners like these turn the site by angles that do not change, and the second half undoes the first.

In a laboratory this turning over is Hahn's echo. On one qubit of IBM's Torino, Q52, the dephasing rate fitted without it on 9 February 2026 is 6.2 times the one that IBM's calibration gives under an echo for that day, and 2.4 times the one for the day before, the part of T₁ taken off each time. Lights that stay for a while would explain a smaller rate under the echo; the fits there do not say what does ([the Torino reading](PROOF_ABSORPTION_THEOREM.md), [the calibrations](../../data/ibm_history/ibm_torino_history.csv)).

## 4. The size the rule needs

**Proposition.** A site meets an outside k times, by any unitaries, and in between the outside moves by itself, by any unitaries. If every meeting is the rule, each with its own f_j, |f_j| < 1, whatever is done to the site in between, then

    d·r ≥ 2^k,

where d is the number of dimensions of the outside and r the rank of the state it starts in, the least number of vectors that state can be mixed of. So an outside that starts in one vector needs at least 2^k dimensions, and in any state (r ≤ d) it needs at least 2^(k/2).

*Proof.* Exchanging the site for another one is among the things that can be done to it, so let k fresh sites stand ready in |+⟩ and send the j-th into meeting j. By the rule it comes out as (1 + f_j X)/2, whatever is read at the others. So the k sites come out as the product of these, whose 2^k eigenvalues ∏_j (1 ± f_j)/2 are all positive. An outside that starts in one vector stays in one vector together with the sites, and so leaves them with no more eigenvalues that are not zero than it has dimensions, d. A mixture of r vectors leaves them with at most d·r. ∎

So n qubits keep the rule for n meetings at most if they start in one vector, and for 2n at most in any state. Both are reached: by n lights in |+⟩, each met once, and by n coins, each met twice, the second time by its X in place of its Z (on a coin the product of any two different words out of 1, Z, X and XZ has the mean zero, so the second meeting notices nothing of the first, whatever was done to the site in between). A list of rows, each row a turn for every meeting, fixed beforehand and drawn with some weight, is an outside too. It leaves the k fresh sites in a mixture of as many vectors as it has rows, so it takes at least 2^k rows. And one light that is set back to |+⟩ after every meeting keeps the rule for as long as one likes. What sets it back belongs to the outside, and that is where the size is then.

**Nearly.** Kept up to a small error, the rule is much cheaper, if each meeting takes only a little. Take as the error the largest difference that any reading at the sites can show in a probability, whatever is done in between. An outside leaves the k fresh sites with at most d·r eigenvalues that are not zero, so its error is at least 1 minus the sum of the d·r largest among the ∏_j (1 ± f_j)/2. A list of as many rows reaches exactly this, with the likeliest rows of *left alone* and *turned by 180°*: the rule is the mean over all 2^k such rows, and leaving out the others changes no probability by more than the weight they had. (The rows can stand in one vector, each with the root of its weight; the sites cannot tell that from a draw.) For f = 1 − 2/k, where γt is close to 1, such a list needs 22 qubits for an error of one percent over a hundred meetings, 35 for a thousand and 48 for ten thousand. No outside that starts in one vector does it with fewer, and in any state it takes at least half as many. But if all the meetings have one and the same f, |f| < 1, the d·r largest add up to at most d·r·((1 + |f|)/2)^k, so in a long enough run no finite outside keeps the rule even nearly.

Time can be cut as finely as one likes. A fading that is e^(−2γt) exactly, at every moment and whatever is done to the site, is the rule for any number of meetings, and no finite outside keeps that up, not even for a short while. [A page of March](../THE_BRIDGE_WAS_ALWAYS_OPEN.md) left open whether the reservoir that γ draws from has a bottom. In the equation taken literally it has none.

Lists of turns have flown on IBM's Kingston: with every turn drawn anew [in May 2026](../../experiments/spectral/THE_FLOW_BETWEEN_TWO_SINGULARITIES.md) (Part B) and [on 11 July](../../experiments/hardware/IBM_CONCENTRATOR_RELOADED.md), and with rows whose turns know of one another [on 5 July](../../experiments/hardware/CONCENTRATOR_AB_MECHANISM_TEST.md).

## 5. Where the missing part stands

Take k new lights that keep the rule, each met once, all at one angle, the site left alone in between, and read not only the site but also the strings with X or Y at the site and Z at some of the lights. A meeting turns X at the site into f·X + s·Y⊗Z, and Y into f·Y − s·X⊗Z: a share f² stays where it was, a share s² goes to a string with one more Z. The strings with Z at exactly j of the lights then carry, as a sum of squares,

    C(k, j)·f^(2(k−j))·s^(2j)·(x² + y²),    j = 0, …, k,

and all of them together x² + y², what the site had at the start. The site alone keeps the part j = 0. The rest is not gone. It stands where the site and its lights are read together, and each light out of reach costs a factor f²: with only m of them at hand, the strings that reach no others carry f^(2(k−m))·(x² + y²) together.

[The double slit page](../quantum/DOUBLE_SLIT_TRANSLATED.md) and [the cat page](../quantum/SCHRODINGERS_CAT_TRANSLATED.md) say that the pattern does not vanish but moves into the correlations. This is the move, written out. The eraser is in it as well: sort the runs by what the lights read along Z, and in every group the site is merely turned, x² + y² as at the start.

Whether anything is entangled is another question. If the lights start in |+⟩ and the site on the surface of its ball, the whole is one vector, and after k meetings the site's vector has a length ℓ with

    1 − ℓ² = (1 − z²)·(1 − f^(2k)).

This is the squared concurrence between the site and all its lights; the lights together have the same Tr ρ² as the site. With fallen coins the strings above carry the same numbers, but site and coins are not entangled, the coins are as they were, and their own Tr ρ² is 2^(−k).

**Who can tell the poles.** Which way a light has turned the site, every light says along Z, a fallen coin too. What the lights can say about the site is another question. An undecided light goes away turned by it, one way from z = 1 and the other way from z = −1. So k of them carry a reading of z off with them: after the one pole and after the other they are two vectors with the overlap f^k. With D the trace distance between the two and V the size of what x + iy has been multiplied by, here |f|^k,

    V² + D² = 1,

the trade of [the double slit page](../quantum/DOUBLE_SLIT_TRANSLATED.md) with nothing left over.

Undecided lights are not special in this. Whatever starts in one vector out there, and leaves the poles of the site where they are, is one vector after the one pole and one after the other, x + iy is multiplied by their overlap, and V² + D² = 1 again. A mixture has at most the mean of their V and the mean of their D, and the mean of points on a circle does not lie outside it: V² + D² ≤ 1. So the poles can be told apart outside at most as well as the coherence has faded, and exactly as well if everything out there together starts in one vector. What differs is by whom. A fallen coin goes away as it came and cannot tell them by itself, D = 0. If the coin and what saw it fall are together in one vector, the two together can, as well as an undecided light alone. If the coin is joined to nothing, nobody can. The site fades the same each time and cannot tell these cases apart. The rule has no memory, but that does not mean that nothing is kept outside; it means that none of it comes back.

Outside, undecided lights and fallen coins can be told apart, though not by reading them along Z. After one meeting Y at the light times Z at its site has the mean s for a light in |+⟩ and 0 for a fallen coin. [The design of the record flight](../../experiments/hardware/RECORD_PARITY_HARDWARE_PREDICTION.md) holds this test ready (the watcher-tomograph pair); it has not flown.

## 6. A chain

N sites with bonds between them, H any Hamiltonian that commutes with X on all sites at once, X^⊗N, as those of the XY, XXZ and Heisenberg chains do. One step M: the bonds for a time τ, then a new light with m = 0 at every site l, independent of all the others, with its f_l ≠ 0, and the lights go. Let F multiply by X on every site, F(ρ) = X^⊗N·ρ, and let p be the product of all f_l. Written on the Pauli strings,

    F·M·F⁻¹ = p·(Mᵀ)⁻¹,    so the eigenvalues of M pair, λ with p/λ.

F exchanges I with X and Z with Y at every site, the letters a light leaves alone with the letters that fade. What paid f_l now pays nothing, and what paid nothing pays f_l; the bonds' part is a rotation, and F commutes with it.

For f_l = e^(−2γ_l τ) the lights do exactly what the dissipator does in the time τ. So M is a step whose pairing [the colouring page](../../experiments/mirror/THE_PALINDROME_AS_A_COLOURING.md) already gives ("Against each term"), here made of nothing but qubits that come and go. As τ → 0 the steps become e^(Lt), and the pairs λ, p/λ of M become the palindrome of L, an eigenvalue Λ with −2Σ_l γ_l − Λ.

A light that leans, with m s ≠ 0, takes less, |f + i m s| in place of |f|, and it turns its site about Z, as a field along Z would. Then λ no longer pairs with p/λ, for any N: the determinant of M has the larger numbers |f_l + i m_l s_l| in it. The smaller loss alone would only put another number in place of p: two lights at every site that lean opposite ways, m and −m, turn nothing between them, and λ pairs with ∏_l |f_l + i m_l s_l|²/λ. The turn can do more: with m = 3/5 at one site the gate finds, in six chains of one and two sites, no number at all in place of p. What such a field does in continuous time is in [the mirror proof](MIRROR_SYMMETRY_PROOF.md).

## 7. What is put in by hand

This page leans on one sentence: *new lights keep coming, none of them joined to the sites before; each meets its site once, along Z, and is left alone until then; nothing else passes from outside to the sites; and each light falls along Z as a fair coin even for someone who knows how all the others fell.* With it the rule is derived, and in place of γ stand how far one meeting turns and how often one comes, γ = −ln f/(2τ) as in section 1. The sentence is not derived. The question where γ comes from has moved one step out and is still open: why should such lights keep coming? For one kind of device something close to it is known: photons let into the readout cavity come, turn the qubit while they stay, and go, and they dephase a transmon at the calculated rate; for what is left when the cryostat is cold, Sears and co-workers suggest the same ([1206.1265](https://arxiv.org/abs/1206.1265), 2012, read in v1; [Gamma is Light](../../hypotheses/GAMMA_IS_LIGHT.md)).

That the fading runs one way in time enters at the same place. A meeting by itself prefers neither way: let the same lights all come back once to a site left to itself, with the site turned over, and every turn is undone. That they come new to the site and do not come back is part of the sentence.

*In between* means between two meetings. Turn the site over in the middle of a meeting and back at its end, and that meeting is undone, since its two halves are two visits of one light. A fading that is built into the laws, with no outside at all, would not mind, though the same dissipator describes it. So an outside like this one could show itself to a hand fast enough to act within a meeting; Arenz, Hillier, Fraas and Burgarth, below, propose this as a test. Whether the lights are undecided or fallen coins no hand at the sites can tell, fast or slow; that is (a).

Lights whose Z is moved between their meetings, by a turn across it or by touching one another along X or Y, are outside the Theorem, not outside the Proposition.

## What others state

- **The arrangement** is known as a collision model. The review by Ciccarello, Lorenzo, Giovannetti and Palma ([2106.11974](https://arxiv.org/abs/2106.11974), 2021, §4.1.1) names three conditions behind its Markovian behaviour: the partners do not interact with each other, are uncorrelated at the start, and meet the system once. For meetings along Z the Theorem says how much of the second the sites can notice: partners may be joined, as long as their readings along Z are independent, all of them together.
- **One qubit's fading as a row of new qubits:** Ziman and Bužek ([quant-ph/0505040](https://arxiv.org/abs/quant-ph/0505040), 2005, §IV and §VI) give the number Tr(V₁σV₀†) per meeting, its powers, and the entanglement of the qubit with all its partners, the 1 − ℓ² of section 5.
- **A partner that stays:** Burgarth and Facchi ([1705.01878](https://arxiv.org/abs/1705.01878), 2017) give one on a line whose spread makes the fading exactly exponential for all times. Arenz, Hillier, Fraas and Burgarth ([1405.7644](https://arxiv.org/abs/1405.7644), 2014, read in v4) have such a partner too, bring everything back by turning the site over, and propose such turns as the test that tells an outside from a fading built into the laws.
- **Entangling against classical noise:** Zurek ([quant-ph/0105127](https://arxiv.org/abs/quant-ph/0105127), §VIII.B) sets the two side by side. Helm and Strunz ([0910.5364](https://arxiv.org/abs/0910.5364), 2009) give a dephasing of two qubits that no mixture of unitaries produces, and note that for one qubit there is none. Their outside, one qubit, turns by itself about another axis than Z, so the Theorem does not speak of it.
