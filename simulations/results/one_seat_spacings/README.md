# The spacings at one lit seat: the tables

The tables of [The Spacings at One Lit Seat](../../../experiments/seats/THE_SPACINGS_AT_ONE_LIT_SEAT.md), written by
[`one_seat_spacings.py`](../../seats/one_seat_spacings.py) `read` from the solver's runs.

| file | what |
|---|---|
| `patterns.txt` | equal light, the random and the reflection-symmetric profile, one site at twice the rate; N = 9, 10; Q = 2, 1.5 and 20 |
| `grades.txt` | the share s of every graded run, against references drawn for that run |
| `references.txt` | three runs in four readings beside their references: uncorrelated, transposition-symmetric, and Ginibre's for one of them |
| `middle_site_series.txt` | N = 9, the middle site's rate from 1.001 to 2 times the rest, the reflection kept |
| `one_seat.txt` | light on one seat alone, N = 8 to 10, and the Krylov chain of the 19-site chain's middle seat |
| `krylov_gate.txt` | the seat run against its Krylov chain run, cluster by cluster, with another seat as control |
| `end_lit_chains.txt` | chains lit at their end: couplings perturbed, drawn at random, and the first coupling V |
| `weights.txt` | the end weights reassigned over the uniform chain's energies, N = 8, 9 (all 24) and 10 (three) |
| `construction.txt` | the reassignment's anchors (end seat, seat Krylov chains), seat 4's couplings at N = 10, the 19-site middle seat's chain, the blind counts |
| `instruments.txt` | the theodolite, the end count and the blind seat on these settings, and the theodolite's readings compared |

Each line of a reading gives ⟨|z|⟩/⟨cos arg z⟩ over the pooled components that are not single-height, the number of
z's, the median over all pieces of their Im span over their Re span ("aspect"), the eigenvalues on the fundamental
domains of all pieces that fall into an occupied 1e-9 cluster ("coinciding"), and the 95 % interval over whole pieces drawn again.
References are drawn per piece in Python and cut as the piece is: uncorrelated points in a disk, a half or a quarter disk as the piece is cut, and
for the chaotic side a complex symmetric Gaussian matrix, or a real one S·N (N real symmetric, S a diagonal of signs)
where the piece's spectrum is closed under conjugation, of the piece's size, capped at 3 000 rows at N = 10.

The runs sit in `runs/`, not kept in git: a CSV of one eigenvalue per row and the solver's log per tag, up to 6 MB each
at N = 10. `python simulations/seats/one_seat_spacings.py run TAG` regenerates a run, one solver at a time, from the
repository root after `dotnet build compute/RCPsiSquared.Cli -c Release`; `read` needs the runs a table names, and
`read instruments` the MirrorWorld build. The runs of 2026-12-20 were made by the solver at commit ae10bc83; for every
run in `runs/`, the couplings and rates the driver builds from its tag equal the logged ones bit for bit.
