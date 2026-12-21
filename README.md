# Logarithmic-Period Approximation in Tournament Quitting Games

Tohid Atashbar. Version v1.3, 14 December 2026. Not yet peer reviewed.

Series. This paper is Part 2 of a series on undiscounted quitting games. Part 1:
[A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games](https://github.com/tatashbar/quitting-games-nonexistence-certificate),
doi:10.5281/zenodo.25037246. Part 3:
[Game 201/2: Exact Nonexistence and the Unattained Zero-Regret Infimum](https://github.com/tatashbar/quitting-game-201-2-exact-nonexistence),
doi:10.5281/zenodo.25059070. Part 4:
[Robust Nonattainment of Nash Equilibrium in a Four-Player Quitting Game](https://github.com/tatashbar/quitting-game-robust-nonattainment),
doi:10.5281/zenodo.25067942. Part 5:
[Exact Nonexistence and Logarithmic Periods in Forked Quitting Games](https://github.com/tatashbar/quitting-games-forked-nonexistence),
doi:10.5281/zenodo.25072200. Part 6:
[Public-State Complexity of Targeted Equilibria in Quitting Games](https://github.com/tatashbar/quitting-games-public-state-complexity),
doi:10.5281/zenodo.25077892. Part 7:
[Private Memory Tradeoffs in Quitting Games](https://github.com/tatashbar/quitting-games-private-memory),
doi:10.5281/zenodo.25078036. Part 8:
[The Rank Boundary for Periodic Equilibrium in Quitting Games](https://github.com/tatashbar/quitting-games-rank-boundary),
doi:10.5281/zenodo.25080276. Part 9:
[Joint Quitting in Approximate Equilibria of Quitting Games](https://github.com/tatashbar/quitting-games-joint-quitting),
doi:10.5281/zenodo.25080673. Part 10:
[Exact Equilibrium and Infinite Clocks in Three-Player Quitting Games](https://github.com/tatashbar/quitting-games-infinite-clocks),
doi:10.5281/zenodo.25102385. Part 11:
[The Cost of Restricting Who Can Quit Together](https://github.com/tatashbar/quitting-games-restricted-supports),
doi:10.5281/zenodo.25181579. Further parts are in preparation. Each part can be read on its own. The current list of
parts, with a link to the repository of each (paper, programs and saved outputs), is at
https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md (section Quitting games).

Archived on Zenodo: https://doi.org/10.5281/zenodo.25039623 (all versions). Version 1.3: https://doi.org/10.5281/zenodo.25204710 . Version 1.2: https://doi.org/10.5281/zenodo.25068356 . Version 1.1: https://doi.org/10.5281/zenodo.25059781 . Version 1.0: https://doi.org/10.5281/zenodo.25039624 .

Changes from version 1.0. Version 1.1 adds the credit to the earlier note named in the summary below: in three
places of Section 2 of the paper and in the reference list. No statement, proof, number or program was changed.

Changes from version 1.1. A footnote on the title names the series of which this paper is a part and the other
parts. No statement, proof, number or program was changed.

Changes from version 1.2. The passages on the existence of approximate equilibria, in the abstract (one changed
sentence), in Sections 1, 2 and 9 and in the last section of the paper, now mention a theorem of Schiffner (2026),
which gives approximate equilibria in every quitting game. The reference list has three new entries. No
theorem, proof, number or program was changed.


## What this is

A paper (`paper/tournament_log_period.pdf`, with its LaTeX source) and the programs that reproduce the exact
arithmetic stated in it and evaluate its profiles on examples, with their saved outputs (`code/` and
`code/outputs/`).

## Summary

In an undiscounted quitting game each player chooses at every date whether to continue or to quit, and the game
ends as soon as somebody quits. Solan (2001) showed that such a game can have no exact Nash equilibrium although it has approximate equilibria of every precision (Solan 1999), and that in his three-player family, for small values of its parameter, the period of a periodic
approximate equilibrium cannot stay bounded as the precision improves. This paper asks how long the period must
be. The companion paper "A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games"
(https://github.com/tatashbar/quitting-games-nonexistence-certificate) gives, for every number n >= 3 of
players, a ball of games built on a tournament among the players, in all n 2^n payoff entries, without exact Nash
equilibrium in independent strategies. For every game in a concentric ball of radius min{1/50, 5/(120n-236)},
for tournaments in which three players beat one another cyclically and every other player is beaten by at least
two of the three, the paper constructs a periodic profile with period at most 3(N+1) whose regret, against
arbitrary unilateral deviations, is at most (3/10) 4^(-N) at every phase, for every integer N >= 0. So a period
of order log(1/epsilon) is enough for regret epsilon. An earlier note in the public repository
elazarg/UniformEquilibrium (folder math/exports, 18 November 2026) states, for a four-player table and an open family of tables near it, periodic profiles with a period of order log(1/epsilon) when the regret and the distance of the payoff from a fixed target are at most epsilon, with a lower bound of that order for such profiles; those tables are
outside the tournament class of this paper, and the proofs of the note were not verified here. The three players
take turns; a balance condition fixes
the total probability with which each quits during its turn, and a geometric subdivision of the turn makes an
immediate quit unprofitable at every date of the turn except its opening date. At the centre of each ball the regret is exactly 4^(-(N+1)) for N >= 1. For Solan's family with bonus epsilon in (0,1) the same construction gives regret
at most epsilon^(N+1)/(1+epsilon)^N with period at most 3(N+1). Within the three-block profiles that have the
balanced block totals, the number of dates must grow logarithmically.

Limits. The nonexistence of exact equilibria is taken from the companion paper and is not proved again. The
existence of approximate equilibria is not what is new: for three players it is a theorem of Solan (1999), and a
later theorem of Schiffner (2026) gives it for every quitting game. What
is proved is the explicit profile, its period and its regret. The lower bound holds only for three-block
profiles with the balanced block totals and with the regret taken at every phase; it is not a lower bound over
all strategies or over all periodic profiles, and an example in the paper (regret 10/91 against 21/124) shows
that it fails for other block totals. The radii are not sharp and decrease like 1/(24n). Tournaments without
such a triangle are not covered. The profiles are in independent strategies, without correlation and without
public signals.

## How to run

Python 3.10 or newer; the standard library is enough (exact rational arithmetic with `fractions`). Each program
is run from `code/`, for example `python3 paper_numbers.py`. `code/README.md` gives the command of each program
and the statement of the paper that it supports. The saved outputs are in `code/outputs/`, one file
`<program>.txt` for each of the four programs that print results. The programs for the nonexistence theorem are in the repository of the companion
paper. To rebuild the paper: `pdflatex tournament_log_period.tex`, three times, in `paper/`; the reference list
is written out in the source, so no bibliography program is needed.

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

Atashbar, T. (2026). *Logarithmic-Period Approximation in Tournament Quitting Games.* Version 1.3, 14 December 2026. https://doi.org/10.5281/zenodo.25039623 (all versions); https://github.com/tatashbar/tournament-quitting-games-logarithmic-period.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
