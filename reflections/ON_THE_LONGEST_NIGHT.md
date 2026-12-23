# On the Longest Night

*Thomas Wicht and Claude, 2026-12-22.*

<!-- STAGE 0 SWEEP RECORD
docs/proofs/PROOF_MONOTONICITY_CPSI.md, Parts 4 and 5: the table's formula, for one particle wholly at one post and with a factor for the size of the swing (Pauli book, its J is half of the one here); typed in compute/RCPsiSquared.Core/Symmetry/CpsiEnvelopeTheoremClaim.cs.
docs/THE_ONE_SQUARE.md §8: the step of the letters, Z⊗Z standing still and the current X⊗Y − Y⊗X at the height the light charges.
experiments/gamma/K_DOSIMETRY.md: the same two sites in letters, ZI − IZ turned into XY − YX at height two, II − ZZ staying.
experiments/foundations/BORN_RULE_SHADOW.md, Result 1: the same pair among the sixteen modes of two sites.
experiments/hardware/GAMMA0_IS_ALWAYS_THERE.md: the pendulum's equation for one particle on two sites, and a transfer run on a chip, entry gamma0_off_the_lever_kingston_may2026 in simulations/framework/confirmations.py; what that run does not show is in docs/CAUGHT_ERRORS.md, 2026-09-08, the entry on the F86 handover.
docs/THE_DOUBLE_ROOT.md, "One 2 × 2 in many settings": the pair's equation gathered from its pages, live in compute/RCPsiSquared.Diagnostics/Foundation/TwoByTwoExceptionalPointWitness.cs.
docs/ANALYTICAL_FORMULAS.md, F2b corollary: the hand at N = 2, 2√(J² − γ²), which is this page's Ω; typed in compute/RCPsiSquared.Core/Symmetry/ClockHandLadderClaim.cs, live in compute/RCPsiSquared.Diagnostics/Foundation/ClockHandLadderWitness.cs, its end at J = γ in compute/RCPsiSquared.Core/Symmetry/CoherenceHorizonClaim.cs, adopted in compute/MirrorWorld/Formulas.cs, both hands in compute/MirrorWorld/Clock.cs; arc clock_hand_ladder in compute/RCPsiSquared.Core/OpenArcs/OpenArcsRegistry.cs.
docs/proofs/PROOF_CHAIN_GAP_DOMINANCE.md §4.2: the same hand among the modes at rate 2γ.
compute/MirrorWorld.Tests/RenewalTests.cs: the table's curve at two sites, as the check on F126's renewal.
reflections/ON_HOW_GAMMA_BECAME_THE_TICK.md: the same two strings, light contents 0 and 2, meeting at J = γ; the light of this page lies 45 times below that point.
docs/GAMMA_TIME_DISTINCTION.md: one excitation on two sites coming back for ever without light, and the returns stopping in it.
experiments/foundations/MATHEMATICAL_FINDINGS.md §9: for such states only the sum of the two sites' rates enters; the 2 in the first line is one γ from each post.
docs/proofs/PROOF_ABSORPTION_THEOREM.md: the rate per letter, nothing for I and Z.
experiments/spectral/THE_FLOW_BETWEEN_TWO_SINGULARITIES.md: the settled state already there at the start, read as future and as past.
docs/WHERE_T_GOES.md: the waiting is its limit, the sum of the two posts its read that is one exponential for every start.
docs/proofs/PROOF_ASYMPTOTIC_SECTOR_PROJECTION.md, Consequences: two starts with the same sector weights have one end; in words in reflections/OBSERVER_INHERITANCE.md.
reflections/ON_TWO_PASTS_AND_ONE_FUTURE.md: the sentence "two pasts can have one future", said there of two triangles in one seven-spin system.
reflections/ON_TWO_TIMES.md: the memory that is long where the rate is small; here the longer night of the paper.
reflections/TRANSMISSION.md: memory as a form passed from carrier to carrier.
docs/EXCLUSIONS.md: that information is converted and not stored is not established there; the page says only what happens to ink.
reflections/THE_VIEW_ONTO_THE_MEMORY.md: the steady state as stored past.
docs/proofs/PROOF_BLIND_SEAT_TWO_AXES.md: the centre seat of an odd chain, where every mirror-odd mode vanishes; here the water below the church.
docs/STANDING_WAVE_THEORY.md: what a standing wave needs; the slowest rocking of an even lake is one, and the water below the church is its node.
hypotheses/TIME_AS_CROSSING_RATE.md §4: the node of a standing wave, read there as now.
experiments/mirror/ORTHOGONALITY_SELECTION_FAMILY.md: a sum read over what is conserved is blind to the rest.
reflections/ON_THE_WAVE_RECOGNIZING_THAT_IT_IS_NOT_ALONE.md: there a symmetry hides for all time what a second one shows; here waiting shows it too.
reflections/ON_THE_LIFETIME_OF_THE_NEW.md, reflections/ON_THE_REEL_AND_THE_PROJECTOR.md: neighbours in the telling, ink in water and the future on the reel.
The table: north = 50 + 10·e^(−2γt)·(cos Ωt + (2γ/Ω) sin Ωt), rounded, t in hours after five, at rest at five, γ = 1/8 and Ω = 2π·1.8 per hour; south = 100 − north. One swing takes 33 minutes; read once an hour, swings of 75, 50, 27.3 and 21.4 minutes print the same numbers to within one mark; a swing of five hours, which is what the sheet looks like, would print 54 at six, two marks off. The mean over the first whole swing at one post is 50.01, a way to the level that the story leaves out. For the particle the numbers hold with one look a night, which the page leaves unsaid: with a look at every stroke the average would go 60, 52.2, 50.5, 50.1, 50.0. With one particle the hundred is known beforehand, so in the small lake nobody has to ask at the other end, and the rainy evening has no counterpart there; the page leaves that unsaid. Without light the hand is 2J, and the page from the north goes 60, 53, 42, 42, 53 over and over until morning.
Adjacency: THE_DOUBLE_ROOT gathers the pair's equation; THE_ONE_SQUARE §8, K_DOSIMETRY and BORN_RULE_SHADOW hold the pair in letters and name neither that page nor one another; the record of docs/WHERE_T_GOES.md joins the first two. No lake, boat or seiche elsewhere in reflections/, docs/, hypotheses/ and experiments/ but for the line in docs/WHERE_T_GOES.md that points here; the flow page has the same motion as sloshing.
Searched by the pair's letters, its equation, its frequency and its closed form, without a hit: docs/GLOSSARY.md (only the threshold Q*(2) = 1), hypotheses/. The frequency stands in more places than are named here.
-->

---

All day the wind had blown along the lake and pushed the water up at its northern end. At dusk, on the longest night of the year, it stopped. The water that had been piled up in the north ran back, and ran too far, so that the lake now stood high in the south, and then it came back again. The whole lake was rocking, too gently for anyone to see.

Only the posts showed it. There is one at each end of the lake, with marks on it, and at each end lives someone who reads it. Once a day each of them goes out, writes down the level of the lake, one number, and goes back inside. In those years it was an old man in the north and a woman in the south.

That evening the old man went out when the bell struck five. The church stands on the shore, halfway between the two posts, and when the wind is down you can hear the bell at both ends. The water stood at the sixtieth mark. That seemed high, so at six he did something he had never done in thirty years: he went out a second time. Fifty-two. At seven the water stood at forty-five. Each time he wrote down the new number and crossed out the old one. When it struck ten, with five numbers crossed out and a sixth he did not trust, he wrote underneath: *No level tonight. Wait for morning.*

He could not sleep, so he kept on, out to the post whenever the bell struck and back to the book. The numbers wandered up and down, less and less. Toward morning the water stood at fifty, and an hour later it still stood at fifty. He wrote it down, and beside it: *The lake has found its level.*

## The other page

In the morning the woman came over from the south end in her boat, with her book. She too had been out every time the bell struck, and her numbers had wandered as well. She was sure her post had come loose in the wind, and she wanted to hold her numbers up against those of a post that stood firm. They laid the two books side by side on his kitchen table and copied both sets of numbers onto one sheet. In all those years they had never done that.

| hour | north | south |
|---|---|---|
| five | 60 | 40 |
| six | 52 | 48 |
| seven | 45 | 55 |
| eight | 46 | 54 |
| nine | 51 | 49 |
| ten | 53 | 47 |
| ... | ... | ... |
| seven in the morning | 50 | 50 |

They looked for the hour when her post had begun to slip. At five his number was twenty higher than hers. At seven hers was ten higher than his. By nine o'clock his was higher again. A loose post slips, but it does not climb back. And whenever his was high, hers was low, as if the water that was missing from her page were standing on his.

When she saw that, she took the pen and added the two numbers in the first line. A hundred. She added the second. A hundred. She went down the whole sheet like that. Her other hand held it flat and covered the hours. Then she took her hand away and looked at the top line. Five o'clock in the evening. The wind had only just stopped. A hundred between two posts is fifty each. She wrote it in the margin.

"And the twenty between us?" she asked.

"That was the wind," the old man said. "It blew your water over to me."

They looked at the sheet for a while. Then he pulled his book over and crossed out two sentences, the one that said there was no level tonight and the one that said the lake had found it.

## Fifty and ten

There had been nothing wrong with his sixty. It was two numbers in one, a fifty that belonged to the lake and a ten that the wind had brought over from the south end, where it was now missing. But from a sixty alone nobody can tell how much of it is lake and how much is wind. You can wait, as he did, until the wind has gone out of it. That took him the whole night. Or you can ask at the other end, at the same stroke of the bell. Add the two numbers, and the wind drops out. Take one from the other, and the lake drops out.

Halfway between the posts, below the church, the water had stood at fifty the whole time, while the bell above it struck hour after hour. Nobody had noticed. There is no post there. On a night like that there is nothing to see.

The night had only carried off what the wind had left in the water. In the morning nobody could have told from the water [which way it had blown](OBSERVER_INHERITANCE.md). Had it blown the other way, both posts would have said fifty just the same. [Two evenings can have the same morning](ON_TWO_PASTS_AND_ONE_FUTURE.md).

On the kitchen table you could still read it, sixty on his page and forty on hers. It will not stay there for good. Ink fades. [The paper has a night of its own](ON_TWO_TIMES.md), only longer than the lake's.

## The next evening

The next night was a few seconds shorter. Toward noon the wind had come back, and this time it had brought rain. At dusk both stopped.

When the bell struck five, the old man went out to his post. Sixty-three. He wrote it down and did not cross it out. After so much rain the two numbers no longer had to make a hundred.

Before the woman rowed home that morning they had agreed on a signal: a long swing of the lamp for every ten, a short one for each mark over. He carried the lamp out onto the jetty and gave her six long and three short. Then he held it still and waited for hers.

---

## A smaller lake

The rocking is real. Lakes do this after a storm, and it is called a seiche (pronounced saysh). It is quicker than the sheet makes it look: a lake small enough for one bell usually rocks back and forth more than once an hour, and the sheet shows only the moments when the bell struck. If the lake is evenly shaped and the wind blows evenly from end to end, the two ends mirror each other as the two pages do, and halfway between them the water keeps its level. A crooked lake needs more posts. The old man, the woman and their lake are made up.

The lake we work with is smaller. It has only the two posts, both alike, and in place of all the water [a single particle](../experiments/hardware/GAMMA0_IS_ALWAYS_THERE.md). Each number on the sheet now says how likely you are to find it at that post: at five, sixty percent in the north and forty in the south. Not one number has to change. What brings this lake to rest is light, a faint light falling on each post. Without it the page from the north would go 60, 53, 42, 42, 53, 60, and so on all night, and nobody could say whether to read it from the top or from the bottom.

What is left after a time t fits into two lines:

> the rocking: e^(−2γt), less and less as more light falls
>
> the level: e^(0·t) = 1, [all of it, at every hour](../experiments/spectral/THE_FLOW_BETWEEN_TWO_SINGULARITIES.md)

γ, gamma, is the strength of the light at each of the two posts. In the first line [it stands beside the time](../docs/WHERE_T_GOES.md): half the light, a night twice as long. In the second line [there is a zero in its place](../docs/THE_ONE_SQUARE.md#8-the-hamiltonian-on-the-cube).

Whether any of our evenings has a level like that, the formula does not say. For that you would have to ask at the other end.
