# Programs for the paper on the rank boundary for periodic equilibrium in quitting games

This folder contains the programs for the finite computations behind the paper "The Rank Boundary for Periodic
Equilibrium in Quitting Games" (Part 8 of a series on undiscounted quitting games). The theorems rest on the
written proofs; the programs check the rational nine-player game G_9 of Section 6 (Theorem 2), its nine-state
public equilibrium, 65 dates of an aperiodic exact equilibrium built as in Section 6.3, and twelve periodic
profiles of the type used for the upper bound of Theorem 2(c). The output of each program, as printed by the
command given below, is in the subfolder `outputs`: `outputs/<name>.txt` for a Python program and
`outputs/<name>_js.txt` for the JavaScript program. The first line of each output file is the command. Section 9
of the paper describes the programs as well.

## Requirements and how to run

- Python 3.11.0 and Node.js 26.15.0 were used for the saved outputs; any Python 3.8 or later and any Node.js
  with BigInt support (10.4 or later) should do. Only the Python standard library (`fractions`, `itertools`,
  `argparse`, `json`, `sys`) and plain Node.js are used. No program reads the network, writes a file or uses
  random numbers; everything is printed to the screen.
- Run every command from this folder. The arithmetic is exact throughout: every payoff, probability, value
  and regret is a Python `Fraction` or a pair of JavaScript BigInts, and every test is an exact comparison.
  Numbers printed as `1.78572e-1` and the like (only in `check_independently.py`) are upper bounds: the exact
  fraction raised to the next number with six significant digits.
- The times below are those of one core of a personal computer. No program prints its run time.
- Players are numbered 0 to 8; player `3k + l` is the player `(k, l)` of the paper, k, l in {0, 1, 2}.
  Coalitions in the data file are bit masks: bit t is set when player t quits.

## check_rank_five_game.py

The program builds G_9 (the matrices C(2,1) and C(3/2,1/2), M_(k,l),(i,j) = A_ki + D_lj, quitters receive 0 in
every coalition, passive players receive 1 when at least two quit, Never pays -1) and checks, exactly: rank of
M equal to 5; zero diagonal; every column sum equal to 6; reciprocal sums M_ij + M_ji in {1, 2}; every
singleton column harms someone; the harm graph is strongly connected; for each of the 502 coalitions with at
least two quitters, the sum over its quitters of the payoff when that quitter alone waits equals the reciprocal
sum (two quitters) or the size (three or more), with minimum 1 (the last statement of Lemma 6.1, used in
Lemma 7.1(c)). For each of the two blocks it checks the edge geometry of Section 6.2: an edge with active label
i starts at e_(i+1), after raw time 1/h ends at (g/h) e_(i-1), the active label is the unique legal zero
coordinate, and the growth factors g/h are 2 and 3. For the public signal of Section 6.4 (p = 1/4, actor
(k+1, l+1) at state (k, l)) it builds the next-state law from the marginals (e_k - p A_(k+1))/(1-p) and
(e_l - p D_(l+1))/(1-p), checks that they equal (2/3, 1/3) and (5/6, 1/6) on the two vertices, and checks for
each state and player the Bellman equation V = p M[:, actor] + (1-p) P V with the values
V_(k',l')(k,l) = [k' = k] + [l' = l], the zero value of the actor now and after Wait, and nonnegative values of
all others. It computes a lower bound on the probability that an opponent quits within two dates when one
player waits (printed under the key `exact_two_date_opponent_kill_min`; it is a lower bound, and its value 1/9
is also the exact minimum) and the bound 1/12 of the proof of Proposition 6.5 (change of the first index, then
a quit). The periods 3 log 2 and 3 log 3 are printed as text; their incommensurability is not computed.
Command: `python3 check_rank_five_game.py`. The output is a JSON summary; expected last lines
`"first_coordinate_only_kill_lower": "1/12"` and `}`. Run time: 0.6 s.

With the option `--table` the program prints, in addition, the complete exact data; this is the data file
`rank_five_game_and_public_signal.json` below (`python3 check_rank_five_game.py --table >
rank_five_game_and_public_signal.json`). Run time: 0.6 s.

It supports: the first sentence of Theorem 2 (Lemma 6.1: class, strongly connected harm graph, rank five); the
edge geometry of the blocks used in Lemma 6.2; the identity of Lemma 6.1 used in Lemma 7.1(c); and Theorem 2(d)
(the Bellman equations, the zero values of the actor and the two-date funding of Proposition 6.5). It does not
check Theorem 2(a), Lemma 6.3, the aperiodicity, or any regret bound of Theorem 2(b) and (c). The pair condition
R_i({i,j}) <= 0 holds by construction (a quitter's payoff is 0) and is not tested separately.

## check_rank_five_game.js

A second check of the same game, written with JavaScript BigInt fractions. It builds M from the two cyclic
matrices and checks: zero diagonal, a negative entry in every column, column sums 6, positive reciprocal sums
with minimum 1, strong connectivity of the harm graph (breadth-first search from every player), rank 5 by
Gauss-Jordan elimination, and for each of the 9 states and 9 players (81 checks) the Bellman equation
V = (1/4) M[:, actor] + (3/4) E[V(next)] of the public signal, with the next-state law (2/3, 1/3) x (5/6, 1/6)
entered directly, and the zero value of the actor after Wait. It prints the growth factors 2 and 3 of the
two triangles (A_01 / (-A_10) and D_01 / (-D_10)). It does not check nonnegativity of the passive values, the
funding of deviations, or the identity for coalitions. Command: `node check_rank_five_game.js`. Expected output
(one line): `{"actors":9,"rank":5,"reciprocalMin":"1/1","closedHarm":true,"triangleRawGrowth":["2/1","3/1"],"publicBellmanChecks":81,"status":"PASS"}`.
Run time: 0.3 s. It supports the first sentence of Theorem 2 and the Bellman equations of Theorem 2(d).

## check_independently.py

A second computation, written separately from the two programs above, with different methods. It reads
`rank_five_game_and_public_signal.json` and

1. rebuilds all 512 coalition rows (Never, 9 singletons, 502 larger coalitions) from the definition of G_9 and
   compares them with the file;
2. checks the class of Theorem 1 from the table (Lemma 6.1): R_i({i}) = 0; M_ij + M_ji equal to 1 when exactly
   one index differs and 2 when both differ; a negative entry, in fact one at most -1/2, in every singleton
   column; R_i({i,j}) <= 0 for both quitters of every pair (in fact 0 for every quitter of every coalition);
   the harm graph strongly connected (reachability forwards and backwards); rank 5 by fraction-free (Bareiss)
   elimination; every column additively separable (w_kl = a_k + b_l) with sum 6; the formulas
   A_(k+1) = 2e_k - e_(k-1) and D_(l+1) = (3e_l - e_(l-1))/2; payoffs bounded by 4 in modulus; and the
   identity for the 502 coalitions with at least two quitters (minimum 1);
3. follows the boundary path of the two blocks in the nine raw coordinates from the point with blocks e_1, e_1
   (common sum 1) up to common sum 2^40, choosing at every point the unique legal active player among the
   zero coordinates and running each leg to its first exit (65 legs). It checks that the first index of the
   active player advances by one exactly when the common sum passes a power of 2 and the second exactly at a
   power of 3 (the two clocks of Section 6.2). Read backwards, the legs are 65 dates of a calendar built as in
   Section 6.3, up to a cyclic relabelling of the indices, which is a symmetry of G_9 (quit probability
   1 - s_(t+1)/s_t at scale s_t): the dates from scale 2^40 down to scale 1, so that both blocks are at vertices
   at its last date rather than at its first. This calendar is an exact equilibrium by the proof of
   Proposition 6.4, and it differs from the calendar of Section 6.3 in the phase of the second block. At all 65
   dates it checks the recursion of the values, the zero value of the active player now and after Wait,
   nonnegative values, Quit paying 0, that no normalised state repeats, and that the survival of the opponents of
   a player over any three consecutive intervals between powers of 2 is at most 1/4;
4. builds, for m = 1, ..., 12, the periodic calendar that repeats the dates of this construction from scale
   2^(3m) down to scale 1 (the last dates of the calendar of step 3); it has the period K_m of Proposition 8.1
   (4, 9, 14, 19, 24, 29, 34, 39, 44, 48, 53, 58 dates), differs from the calendar A_m of Proposition 8.1 only in
   the phase of the second block, and satisfies the bound of Proposition 8.1 by the same proof. For each of these
   calendars it computes for every player the exact value and the exact best value of any unilateral stopping
   deviation (policy iteration on the phases, verified at the end to dominate Quit and Wait at every phase). The
   initial regret is below the bound 16 * 4^(-m) of Proposition 8.1 in every case (from 0.179 at m = 1 to
   2.58e-10 at m = 12, not monotone in m). J = 0 holds by construction (one possible quitter per date) and is
   printed, not computed;
5. rebuilds the nine-state public signal of Section 6.4 from its description and compares the transition
   matrix and the actors with the file; solves the linear system for the values and compares them with the
   file; computes for every player the best value of any unilateral stopping deviation from every state by
   exact policy iteration (regret 0 everywhere, so the profile is an exact equilibrium at every state; since the
   signal is an exogenous Markov chain and the opponents respond only to its current state, no deviation using
   more of the history does better); and computes the least probability that an opponent quits within two
   dates (1/9) and the first-index bound 1/12.

Every number it shares with the two programs above agrees with them. Command: `python3 check_independently.py`
(optional arguments: the path of the data file, then the largest m, default 12). Expected last line: `PASS`.
Run time: 1.6 s.

It supports: the first sentence of Theorem 2 (Lemma 6.1); Theorem 2(d) (exact public equilibrium with J = 0 and
nine states); Theorem 2(a) on a finite stretch of 65 dates only (the conditions of the calendar at these dates
and the clock structure, not the infinite calendar, its funding over all dates or its aperiodicity); and the
upper bound of Theorem 2(c) at twelve values of m (initial regret of explicit periodic profiles of period at
most 58), not as an asymptotic statement.

## What the programs do not show

Theorem 1 (rank at most four: Sections 4 and 5, the period bounds |S| and 5|S| - 10) has no program. For
Theorem 2: the impossibility of a closed route (Lemma 6.3, incommensurability of 3 log 2 and 3 log 3), the
aperiodicity of the exact equilibrium of Theorem 2(a) and its funding over all dates, the regret floors of
Theorem 2(b) and the exclusion of exact ultimately periodic equilibria, the lower bound of Theorem 2(c)
(Appendix A) and the explicit floors of Corollary A.8 rest on the written proofs only. The programs do not show
that nine is the least number of public states.

## Data file

- `rank_five_game_and_public_signal.json` (61 kB): written by `python3 check_rank_five_game.py --table`; the
  summary keys of the plain run, then `index_order` (player t is the pair `index_order[t]`),
  `singleton_matrix` (M as exact fractions, rows = recipients, columns = quitters), `payoffs_by_mask` (for
  each of the 512 bit masks, the payoff of each of the nine players; mask 0 is Never), `public_transition`
  (the 9 x 9 transition matrix of the public signal), `public_emit` (the actor at each state) and
  `public_conditional_values` (the value of each player at each state).
