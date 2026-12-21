# The Rank Boundary for Periodic Equilibrium in Quitting Games

Tohid Atashbar. Version v1.0, 11 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25080276 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25080277 .

Series. This paper is Part 8 of a series on undiscounted quitting games. Part 1:
[A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games](https://github.com/tatashbar/quitting-games-nonexistence-certificate),
doi:10.5281/zenodo.25037246. Part 2:
[Logarithmic-Period Approximation in Tournament Quitting Games](https://github.com/tatashbar/tournament-quitting-games-logarithmic-period),
doi:10.5281/zenodo.25039623. Part 3:
[Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum](https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence),
doi:10.5281/zenodo.25059070. Part 4:
[Robust Nonattainment of Nash Equilibrium in a Four-Player Quitting Game](https://github.com/tatashbar/quitting-game-robust-nonattainment),
doi:10.5281/zenodo.25067942. Part 5:
[Exact Nonexistence and Logarithmic Periods in Forked Quitting Games](https://github.com/tatashbar/quitting-games-forked-nonexistence),
doi:10.5281/zenodo.25072200. Part 6:
[Public-State Complexity of Targeted Equilibria in Quitting Games](https://github.com/tatashbar/quitting-games-public-state-complexity),
doi:10.5281/zenodo.25077892. Part 7:
[Private Memory Tradeoffs in Quitting Games](https://github.com/tatashbar/quitting-games-private-memory),
doi:10.5281/zenodo.25078036. Part 9:
[Joint Quitting in Approximate Equilibria of Quitting Games](https://github.com/tatashbar/quitting-games-joint-quitting),
doi:10.5281/zenodo.25080673. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Part 11:
[The Cost of Restricting Who Can Quit Together](https://github.com/tatashbar/quitting-games-restricted-supports),
doi:10.5281/zenodo.25181579. Further parts are in preparation. Each part can be read on its own. The current
list of parts, with a link to the repository of each (paper, programs and saved outputs), is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).


## What this is

A paper (`paper/rank.pdf`, with its LaTeX source `paper/rank.tex`) and the programs that check its nine-player
example, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: two Python programs and one JavaScript program (run with Node.js), the data file
  `rank_five_game_and_public_signal.json`, and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## Summary

In an undiscounted quitting game each player chooses at every date whether to quit, and the game ends at the
first date at which somebody quits. Before the end, a strategy in independent strategies without a public signal
is a sequence of quit probabilities. The paper asks when an exact Nash equilibrium can be chosen periodic in the
date. It studies the class of games in which for any two players the payoffs that each receives when the other
quits alone, measured from its own payoff for quitting alone, have a positive sum, every solo quit harms some
player, and no player gains by quitting together with one other player. The harm graph has an arrow from j to i
when a solo quit of j harms i.

The paper proves two theorems.

1. Rank at most four. Let S be a sink component of the harm graph (a strongly connected set of players whose
   solo quits harm nobody outside S) and r the rank of the matrix of solo-quit payoffs within S. Then r is at
   least 3. If r is 3 or 4, there is an exact equilibrium, exact at every date, with one possible quitter at
   each date, whose quit probabilities are periodic from the first date, with period at most |S| at rank three
   and at most 5|S| - 10 at rank four. At rank three with rational payoffs the quit probabilities are rational.
   Nothing is assumed about payoffs of coalitions of three or more players or about the payoff when nobody quits.
2. A rank-five game. In one rational nine-player game of the class, with a strongly connected harm graph and
   rank five:
   (a) there is an exact equilibrium, exact at every date, with rational quit probabilities and one possible
   quitter at each date, that is not periodic, even after finitely many dates;
   (b) no exact equilibrium is periodic after finitely many dates, and for every bound on the transient and the
   period the regret of such profiles is bounded below by a positive number;
   (c) the least period d(epsilon) of profiles, periodic from the first date, with initial regret at most
   epsilon satisfies log(1/epsilon)/73 <= d(epsilon) <= 3.61 log(1/epsilon) + 15 for epsilon <= e^-400;
   (d) a public Markov signal with nine states, independent of play, supports an exact equilibrium.

## What is not claimed

- Theorem 1 is an existence result. The bounds |S| and 5|S| - 10 are not shown to be attained, and at rank
  four it is not known whether the quit probabilities can be chosen rational.
- Nothing is claimed for rank five or more in general; Theorem 2 concerns one game.
- The floors in (b) are obtained by compactness. The constants 1/73 and e^-400 in (c), and the explicit floors
  derived from them, are what the proofs give and are crude.
- The lower bound in (c) concerns the regret at the first date and periods common to all players; the upper
  bound concerns the regret at the first date.
- It is not claimed that nine is the least number of public states.
- The results concern Nash regret in independent strategies; they do not cover correlated strategies or
  continuous time.
- Several ingredients come from the literature and from earlier parts of the series (see below).
- The results have not yet been peer reviewed.

## Relation to earlier work

The calendar built from a closed route of solo-quit legs is the balanced Bellman cycle of public notes of
E. Gershuni (repository elazarg/UniformEquilibrium, note of 23 October 2026, commit 5ecc8b8, and a Lean file of
22 August 2026) and of the repository bocowgill/planar-quitting-games of B. Cowgill (27 November 2026); each leg
is one application of the operator of Ashkenazi-Golan, Krasikov, Rainer and Solan (2026). At rank three the
perimeter walk is Cowgill's construction for planar singleton payoffs, and the three-player game of Flesch,
Thuijsman and Vrieze (1997) is an earlier instance. For four players, a Jordan-curve argument on the boundary of
the tetrahedron is in notes of Gershuni of 18 November 2026 (commits 97e6f17 and fc597a1). Regret floors at
fixed periods and least periods of order log(1/epsilon) in games without exact equilibrium are in notes of
Gershuni of 18 November 2026 (commits b414fa1 and cead5ed) and in Part 5; Part 2 has upper bounds of this order.
The model of an exogenous public Markov signal is in a note of Gershuni of 11 October 2026 (commit 16121a7) and
in Part 6.
Exactness without subdivision on a triangle of players is in Remark 1 of Part 2 and Theorem 4 of Part 5. Solan
and Vieille (2001) prove that approximate equilibria exist when each player prefers to quit alone rather than to
quit with other players (as restated by Solan and Solan, 2020); the nine-player game satisfies this if the
preference is read weakly. The proofs of the notes of Gershuni were not verified here, and the paper does not
depend on them.
What the paper adds is Theorem 1 for every sink component of rank three or four with any number of players, the
bound 5|S| - 10, and at rank five a game that has an exact equilibrium but none that is periodic, with the
order log(1/epsilon) of the least period and a nine-state public equilibrium.

## How to run

The Python programs need Python 3.8 or later and use only the standard library; the JavaScript program needs
Node.js with BigInt support. `code/README.md` gives the command of each program, the statement of the paper
that it supports and the last line that it prints. Run every command from the folder `code/`:

- `python3 check_rank_five_game.py` checks the nine-player game and its public equilibrium
  (with `--table` it prints the data file).
- `node check_rank_five_game.js` checks the game and the public equilibrium a second time.
- `python3 check_independently.py` reads the data file and checks the game, 65 dates of an aperiodic calendar of
  the construction used for 2(a), twelve periodic profiles of the type used for the upper bound and the exact
  regret of the public equilibrium.

All arithmetic is exact (Python fractions, JavaScript BigInt fractions). The saved outputs are in `code/outputs/`.

## How to build the paper

Run `pdflatex rank.tex` three times in `paper/`. The reference list is written out in the source, so no
bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Claude Fable 5.2
(Anthropic) and Astra 6.2 (OpenAI), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Rank Boundary for Periodic Equilibrium in Quitting Games.* Version 1.0, 11 December 2026. https://doi.org/10.5281/zenodo.25080276 (all versions); https://github.com/tatashbar/quitting-games-rank-boundary.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
