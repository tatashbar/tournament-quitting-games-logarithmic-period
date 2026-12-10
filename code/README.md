# Programs and saved outputs

Programs for "Logarithmic-Period Approximation in Tournament Quitting Games".
Every program is run from this folder (`cd code`, then `python3 <name>.py`). `triangle_examples.py` reads the
output of `triangle_profile.py` from `outputs/triangle_profile.txt` and imports `periodic_regret.py` from this
folder.

No proof in the paper depends on a program. The programs reproduce the finite arithmetic that the paper states and
evaluate the profiles exactly on examples.

## Packages

Python 3.11.0. Standard library only; no other package is needed. Python 3.10 or newer is required
(`int.bit_count` is used). All arithmetic is exact rational arithmetic (`fractions.Fraction`); no program uses
floating point for a printed number.

## What is shipped

- `outputs/<name>.txt` holds the printed output of the program of the same name (the output only, without the
  command). `outputs/triangle_regret_check.txt` is the output of `triangle_regret_check.py --full`.
  All outputs are from runs made on 10 December 2026 with Python 3.11.0.
- `periodic_regret.py` is byte-identical to the program of the same name in the repository of the companion paper "A Finite Certificate for Exact-Equilibrium Nonexistence in Cyclic Quitting Games", called the methods paper below.
  It is kept identical on purpose, including the name `fixture` of its command-line argument (the input file).
  Here it is used by `triangle_examples.py`; it has no saved output of its own in this folder.
- The programs for Theorem A and Corollary B (Theorem 2 and Corollary 5 of the methods paper) are not repeated
  here. They are in the repository of the methods paper:
  https://github.com/tatashbar/quitting-games-nonexistence-certificate
- Run times are wall times of a single run on a desktop computer; they are a guide only.

## Notation in the programs and outputs

The paper's words and symbols are on the left.

| Paper | Programs and outputs |
|---|---|
| date; quit probability | stage (also microstage; a row of `period`); hazard |
| block of player j; block total, balanced total q_j | block; `aggregate` |
| i beats j (i -> j) | arc or edge `(i, j)`; a tournament is `edges`, `arcs` or an "orientation" |
| the directed triangle 0 -> 1 -> 2 -> 0 | `triangle` or `cycle` |
| r_i(S), normalized reward when exactly S quits | `payoffs[S][i]`, S a bit mask (player j has bit 2^j) |
| raw payoff entries | `raw_payoffs_with_never_at_zero` (row 0 is the vector d) |
| d_i, the payoff when nobody ever quits | `never` |
| L_j = r_{j+1}({j}), m_j = -r_{j-1}({j}), a_j | in `triangle_profile.py`, `L[i]` and `m[i]` are indexed by the receiving player: `L[i]` = r_i({i-1}), `m[i]` = -r_i({i+1}); its `a[i]` is the paper's a_i |
| ell_n = 3(n-2) + 1/10 | `ell` (`ELL` = 61/10 in `triangle_regret_check.py`) |
| r_n; eta_n = 2 r_n | `raw_radius` (`RHO` = 1/50); `eta` (`t` in `triangle_regret_check.py`) |
| V_i(j), the value at the opening of block j | `boundary` |
| L_-(alpha + alpha^2) - m_+, the number in the outsider condition of Lemma 4 | `outsider_margin`, "outsider coefficient margin" |
| margins of (T1), (T2), (T3) on the box of Corollary B | `exact_margins` |
| the bound (3/10) 4^(-N) | `bound`, `cap` |
| regret at every phase | `all_phase_max_regret`; "regret" |
| Gamma_n and points of the ball around it | modes `center`, `parity`, `moment` (`triangle_profile.py`); payoff tables `midpoint`, `all_low`, `all_high`, `staggered` (`triangle_regret_check.py`) |

## Notes for a reader who reruns

- The saved outputs have LF line endings; on Windows a redirected run writes CRLF, so compare after removing carriage returns.
- Every program stops with an error (a failed `assert`) if a checked equation or inequality fails or a computed
  number differs from the value written into the program, except `paper_numbers.py`, which prints each computed
  number next to the value stated in the paper and reports a difference instead of stopping.
- If Python is started in isolated mode (`python3 -I`), the folder of the program is not on the import path and
  `triangle_examples.py` cannot import `periodic_regret`; start Python normally, or add this folder to the path.
- Four-player tournaments. Remark 6 counts 32 tournaments on four labelled players with a qualifying
  triangle. `triangle_profile.py` (`valid_orientations`) and `triangle_regret_check.py` enumerate the 24 of them
  that have no source and no sink; the other 8 are those in which the outsider is beaten by all three players of
  the triangle. `paper_numbers.py` enumerates all 32 (and prints both counts) and computes the exact regret of
  Proposition 3 for all of them.
- `triangle_profile.py` evaluates the construction in 24 cases: n = 3, 4, 5, 7, N = 5 and 15, and three payoff
  tables for each n (Gamma_n and two patterns on the boundary of the ball). These are points of the ball, not the
  ball; the statements for the whole ball are proved in the paper. Its containment check accepts positive
  singleton rewards up to 3(n-2)+1, a wider interval than the box of Corollary B (which ends at 3(n-2)+1/5);
  every example lies within ell_n +- eta_n, inside the narrower interval, and `paper_numbers.py` checks the
  containment of the whole box of the proof of Theorem 1.
- `triangle_regret_check.py` shares no code with the other programs. Without `--full` it uses N = 15 for the
  first tournament and N = 3 for the other 23 (about 10 s).
- `paper_numbers.py` computes regrets with its own short evaluator, by the reduction stated after Lemma 3 (the
  supremum over all plans is the best of never quitting and the quit dates within one period).

## The construction and its examples

| Program | Command | Time | Output | What it computes | Supports |
|---|---|---|---|---|---|
| `triangle_profile.py` | `python3 triangle_profile.py` | 1 s | `triangle_profile.txt` | for n = 3, 4, 5, 7: a tournament with a qualifying triangle, Gamma_n, r_n, eta_n, the number L_-(alpha + alpha^2) - m_+, the margins of (T1) to (T3) on the box of Corollary B; in each of the 24 cases: the balanced totals from the closed form, with the identities of Lemma 1 and V_i(i) = V_i(i+1) = 0, V_i(i-1) = L_{i-1} q_{i-1} checked exactly, the values at the block openings, and the masses of the factor-4 profile with at most N+1 dates per block; the 24 four-player tournaments with no source and no sink, each with one qualifying triangle; N and the period 3(N+1) for the tolerances 10^-9 and 10^-12 | Lemmas 1 and 2; Proposition 1; Lemma 4; Theorem 1(b) on example games; Remark 6 (at most one qualifying triangle) for these 24 tournaments; Table 3 (second column, two rows) |
| `triangle_examples.py` | `python3 triangle_examples.py outputs/triangle_profile.txt` | 7 s | `triangle_examples.txt` | the exact regret of each of the 24 profiles at every phase and for every player (3762 player-phase pairs), each at most (3/10) 4^(-N); largest ratio to that bound 29/30, that is regret (29/100) 4^(-N) = (1/4 + eta_4) 4^(-N); at Gamma_4 with N = 15 the period is 48 and the regret 1/4294967296 | Proposition 1; Theorem 1(b) on example games; Proposition 3 (Gamma_4, N = 15) |
| `periodic_regret.py` | used by `triangle_examples.py`; alone: `python3 periodic_regret.py <input.json>` | - | - | exact values, best-response values and regrets of a periodic profile at every starting phase, against all plans (any first quit date and never quitting) | Lemma 3 (Proposition 1 of the methods paper) |

## Second computation of the regrets

| Program | Command | Time | Output | What it computes | Supports |
|---|---|---|---|---|---|
| `triangle_regret_check.py` | `python3 triangle_regret_check.py --full` | 68 s | `triangle_regret_check.txt` | four players: the 24 tournaments in which every player has an attacker and a victim (no source and no sink), four payoff tables each (Gamma_4 and three points of the ball), N = 15 (period 48); the balanced totals by elimination and the regret by its own code; at Gamma_4 the totals are 51/61 and the regret is exactly 4^(-16) = 1/4294967296; the largest regret times 4^N on the four tables (1/4, 21/100, 29/100, 29/100); the number 131086/2356225 of Table 2 for n = 4; it also checks, without printing them, the margins 77/230, 4/5, 19/5 of Corollary B for n = 4 | Proposition 3 (four players); Theorem 1(b) on example games; Table 2 (n = 4, last column) |

## Numbers stated in the paper

| Program | Command | Time | Output | What it computes | Supports |
|---|---|---|---|---|---|
| `paper_numbers.py` | `python3 paper_numbers.py` | 2 min | `paper_numbers.txt` | every number stated in the paper, from the definitions, each next to the paper's value: r_n and its formula; the balanced totals of Lemma 1 (1/2, 21/31, 51/61, 81/91) and the determinant 1 - 1/A; the factor 4; Corollary 1 for eps = 1/10, 1/4, 3/10, 1/2, 9/10 and N = 0 to 5 (exact regrets, equal to the bound) and the period for delta = 10^-6; equal steps (Remark 3); Proposition 2 on random balanced profiles and on the fewest-date schedules at Gamma_4, and the period bound 3 log_4(3/(10 eps)) + 6 after it; Remark 4 (4/65, 2/13, 49/26, 6/35, 27/14, 10/91, 8/455, 4/91, 21/124, 3/20, 93/50, 4/25, 2221/310); the constants of the proof of Theorem 1(b) (2/155, 7992/9025, 29/100, 24/25, 125/29) and its inequalities for n = 3 to 400; Remark 5 (60286/5221225, -100514/9211225, and the sign for n = 6 to 2000); Table 2 and the margins of Corollary B; Remark 6 by enumeration of all tournaments for n = 3 to 6 and by its formulas (for four players 32 = 24 + 8); Proposition 3 for every tournament with a qualifying triangle for n = 3, 4, 5 (N = 0 to 8) and N = 15 at Gamma_4; Table 3. Numbers that the paper does not state (the six-player counts, the factor 5, 323/50) are printed at the end under the heading "Not stated in the paper" and are not compared | Theorem 1; Lemma 1; Proposition 1; Corollary 1; Remark 3; Proposition 2; Remark 4; Remark 5; Table 2; Remark 6; Proposition 3; Table 3 |
