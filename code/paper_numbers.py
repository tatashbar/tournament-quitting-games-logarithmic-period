#!/usr/bin/env python3
"""Every number stated in the paper, computed from the definitions.

All arithmetic is exact (fractions.Fraction and integers); no printed number
uses floating point.  Each computed number is printed next to the value that
the paper states, with "agrees", or with "DIFFERS" and the difference.  For a
stated upper or lower bound the program prints the exact value and whether it
respects the bound.  The program does not stop at a difference; the last line
counts the differences.

Notation (that of the paper):
  n             number of players, n >= 3.
  i -> j        i beats j; j is a victim of i and i an attacker of j.
  triangle      players 0 -> 1 -> 2 -> 0 (indices modulo 3); an outsider is any
                other player.  The triangle is qualifying if every outsider is
                beaten by at least two of its three players.
  r_i(S), d_i   normalized reward of i when exactly the set S quits (r_i({i}) = 0),
                and the payoff when nobody ever quits.
  L_j, m_j, u_j L_j = r_{j+1}({j}), m_j = -r_{j-1}({j}), u_j = r_j({j, j+1});
                a_j = L_{j+1}/m_j, A = a_0 a_1 a_2.
  q_j           balanced block totals (Lemma 1).
  Gamma_n       the centre of the ball: a victim of a lone quitter receives
                ell_n = 3(n-2) + 1/10, an attacker -1; the winner of a pair 1/4,
                the loser -1; a player outside a set of two or more quitters
                3/50; a quitter with two or more others -1; d_i = -1.
  r_n, eta_n    min{1/50, 1/(8 ell_n)} and 2 r_n.
  date, quit probability, mass
                in block j only player j is active; at a date with mass c
                before it and c' after it, j quits with probability
                (c' - c)/(1 - c).  The factor-phi profile of Proposition 1 has
                masses c_{j,k} = min{q_j, phi^(k-1-N)}.
  regret        regret at every phase: the largest gain, over all players,
                all dates of the period and all plans (any quit date, or
                never), against the profile of the others.

The regret is computed by the reduction stated after Lemma 3 (also part of
Proposition 1 of the methods paper): from a date k, quitting first at a date
r + sT pays Nv + lambda^s (U_r - Nv), monotone in s, so the supremum over all
plans is the largest of the payoff of never quitting and the payoffs of the
quit dates within one period.

Parts of the output follow the paper: Section 3 and Theorem 1 (radius),
Lemma 1, Proposition 1, Corollary 1, Remark 3, Proposition 2, Remark 4,
Theorem 1(b), Remark 5, Table 2, Remark 6, Proposition 3, Table 3.  A few
further numbers, which the paper does not state, are printed at the end under
the heading "Not stated in the paper"; they are not compared.

Run:  python3 paper_numbers.py   (standard library only)
"""
import random
from fractions import Fraction as F
from itertools import combinations
from math import comb

DIFFERENCES = []
NOT_STATED = []


def fmt(x):
    """Fractions as p/q, also inside tuples and lists."""
    if isinstance(x, (tuple, list)):
        return "(" + ", ".join(fmt(y) for y in x) + ")"
    return str(x)


def show(label, computed, stated=None):
    """Print a computed number; with a stated value, compare them."""
    if stated is None:
        print(f"  {label}: {fmt(computed)}")
        return
    if computed == stated:
        print(f"  {label}: {fmt(computed)}   (paper: {fmt(stated)})   agrees")
        return
    extra = ""
    if isinstance(computed, (int, F)) and isinstance(stated, (int, F)) and not isinstance(computed, bool):
        extra = f", difference computed - paper = {F(computed) - F(stated)}"
    print(f"  {label}: {fmt(computed)}   (paper: {fmt(stated)})   DIFFERS{extra}")
    DIFFERENCES.append(label)


def show_bound(label, computed, bound, kind="<="):
    """A stated bound: print the exact value and whether it respects the bound."""
    ok = computed <= bound if kind == "<=" else computed >= bound
    word = "agrees" if ok else "DIFFERS (bound violated)"
    print(f"  {label}: {fmt(computed)} {kind} {fmt(bound)} (paper's bound)   {word}")
    if not ok:
        DIFFERENCES.append(label)


# ------------------------------------------------------------------ games, profiles, regret

class Game:
    """Normalized rewards r(i, S) for a nonempty quitting set S (bit mask; player j has bit 2^j), and d_i."""

    def __init__(self, n, reward, never):
        self.n, self.reward, self.d = n, reward, list(never)
        self._cache = {}

    def r(self, i, S):
        if (i, S) not in self._cache:
            self._cache[(i, S)] = self.reward(i, S)
        return self._cache[(i, S)]


def centre_game(n, beats, ell):
    """Gamma_n for the tournament `beats` (set of pairs (i, j) with i -> j)."""
    def reward(i, S):
        members = [k for k in range(n) if S >> k & 1]
        if len(members) == 1:
            j = members[0]
            return F(0) if j == i else (ell if (j, i) in beats else F(-1))
        if not S >> i & 1:
            return F(3, 50)
        if len(members) == 2:
            j = members[0] if members[1] == i else members[1]
            return F(1, 4) if (i, j) in beats else F(-1)
        return F(-1)
    return Game(n, reward, [F(-1)] * n)


def solan_game(eps, all_three=F(-1), never=F(-1), outside_pair=F(0)):
    """G_eps: three players 0 -> 1 -> 2 -> 0, L_j = 2, m_j = 1, u_j = eps, pair loser -1.
    Defaults as in the paper: three quitters -1, d_i = -1, a player outside a quitting pair 0;
    the paper says that these rewards do not enter (proof of Corollary 1)."""
    def reward(i, S):
        members = [k for k in range(3) if S >> k & 1]
        if len(members) == 1:
            j = members[0]
            if j == i:
                return F(0)
            return F(2) if i == (j + 1) % 3 else F(-1)
        if len(members) == 2:
            if i not in members:
                return outside_pair
            j = members[0] if members[1] == i else members[1]
            return eps if j == (i + 1) % 3 else F(-1)
        return all_three
    return Game(3, reward, [never] * 3)


def date_numbers(game, row, i):
    """For player i at one date with quit probabilities `row`: Q (quit now),
    mu (reward from the opponents' quitting if i continues), lambda (all opponents continue)."""
    others = [j for j in range(game.n) if j != i and row[j] != 0]
    Q = mu = F(0)
    lam = F(1)
    for j in others:
        lam *= 1 - row[j]
    for k in range(len(others) + 1):
        for subset in combinations(others, k):
            prob, S = F(1), 0
            for j in others:
                if j in subset:
                    prob *= row[j]
                    S |= 1 << j
                else:
                    prob *= 1 - row[j]
            Q += prob * game.r(i, S | 1 << i)
            if S:
                mu += prob * game.r(i, S)
    return Q, mu, lam


def cyclic_solve(a, b, never):
    """x[t] = a[t] + b[t] x[t+1 mod T]; if the product of the b is 1 the game never ends: x = never."""
    T = len(a)
    acc, surv = F(0), F(1)
    for t in range(T):
        acc += surv * a[t]
        surv *= b[t]
    x = [None] * T
    x[0] = never if surv == 1 else acc / (1 - surv)
    nxt = x[0]
    for t in range(T - 1, 0, -1):
        nxt = a[t] + b[t] * nxt
        x[t] = nxt
    return x


def value_tables(game, period):
    """Per player: (Y, sup over plans, payoff of never quitting), each a list over the phases."""
    T = len(period)
    tables = []
    for i in range(game.n):
        Q, mu, lam = zip(*(date_numbers(game, row, i) for row in period))
        Y = cyclic_solve([row[i] * Q[t] + (1 - row[i]) * mu[t] for t, row in enumerate(period)],
                         [(1 - row[i]) * lam[t] for t, row in enumerate(period)], game.d[i])
        never = cyclic_solve(list(mu), list(lam), game.d[i])
        # phase 0: best of never quitting and the quit dates 0..T-1 of the first period
        best0, pay, surv = never[0], F(0), F(1)
        for t in range(T):
            best0 = max(best0, pay + surv * Q[t])
            pay += surv * mu[t]
            surv *= lam[t]
        best = [best0] * T
        for t in range(T - 1, 0, -1):                 # quit now, or continue and act optimally later
            best[t] = max(Q[t], mu[t] + lam[t] * best[(t + 1) % T])
        tables.append((Y, best, never))
    return tables


def regret(game, period):
    return max(max(b - y for y, b in zip(Y, best)) for Y, best, _ in value_tables(game, period))


def balanced_totals(L, m):
    """Lemma 1: L[j] = L_j, m[j] = m_j; a_j = L_{j+1}/m_j.  q is None when A <= 1."""
    a = [L[(j + 1) % 3] / m[j] for j in range(3)]
    A = a[0] * a[1] * a[2]
    q = [(1 - 1 / A) / (1 + 1 / a[j] + 1 / (a[j] * a[(j + 1) % 3])) for j in range(3)] if A > 1 else None
    return a, A, q


def geometric_masses(q, phi, N):
    """c_k = min{q, phi^(k-1-N)}, k = 1..M, M the smallest k with phi^(k-1-N) >= q."""
    masses, k = [], 1
    while True:
        c = min(q, F(phi) ** (k - 1 - N))
        masses.append(c)
        if c == q:
            return masses
        k += 1


def profile(n, triangle, block_masses):
    """Rows of quit probabilities: blocks of triangle[0], [1], [2] in this order."""
    rows = []
    for actor, masses in zip(triangle, block_masses):
        c = F(0)
        for c_next in masses:
            row = [F(0)] * n
            row[actor] = (c_next - c) / (1 - c)
            rows.append(row)
            c = c_next
    return rows


def smallest_N(constant, phi, eps):
    N = 0
    while constant / F(phi) ** N > eps:
        N += 1
    return N


def smallest_power(base, target):
    M, power = 0, F(1)
    while power < target:
        M, power = M + 1, power * base
    return M


def ell_r_eta(n):
    ell = 3 * (n - 2) + F(1, 10)
    r = min(F(1, 50), 1 / (8 * ell))
    return ell, r, 2 * r


# ------------------------------------------------------------------ tournaments

def tournaments(n):
    """All tournaments on n labelled players, as sets of pairs (i, j) with i -> j."""
    pairs = list(combinations(range(n), 2))
    for bits in range(1 << len(pairs)):
        yield {p if bits >> k & 1 else p[::-1] for k, p in enumerate(pairs)}


def qualifying_triangles(n, beats):
    """Directed triangles (x, y, z), x -> y -> z -> x, x the least, every outsider beaten by two of them."""
    found = []
    for a, b, c in combinations(range(n), 3):
        for x, y, z in ((a, b, c), (a, c, b)):
            if (x, y) in beats and (y, z) in beats and (z, x) in beats:
                if all(sum((t, o) in beats for t in (x, y, z)) >= 2 for o in range(n) if o not in (a, b, c)):
                    found.append((x, y, z))
    return found


def every_player_has_attacker(n, beats):
    return all(any((j, i) in beats for j in range(n) if j != i) for i in range(n))


def no_source_no_sink(n, beats):
    return all(0 < sum((i, j) in beats for j in range(n) if j != i) < n - 1 for i in range(n))


# ------------------------------------------------------------------ the parts of the paper

def part_radius():
    print("Section 3 and Theorem 1: the radius")
    for n in (3, 4, 5, 6):
        show(f"r_{n}", ell_r_eta(n)[1], {3: F(1, 50), 4: F(1, 50), 5: F(5, 364), 6: F(5, 484)}[n])
    show("r_n = 5/(120n - 236) for n = 5..1000",
         all(ell_r_eta(n)[1] == F(5, 120 * n - 236) for n in range(5, 1001)), True)
    show("first n with r_n < 1/50 (the cap 1/(8 ell_n) binds from there on)",
         next(n for n in range(3, 100) if ell_r_eta(n)[1] < F(1, 50)), 5)
    show("1/r_n - 24n for n = 5..1000 (one constant, so r_n decreases like 1/(24n))",
         sorted({1 / ell_r_eta(n)[1] - 24 * n for n in range(5, 1001)}), [F(-236, 5)])
    print()


def part_lemma1():
    print("Lemma 1: balanced totals")
    a, A, q = balanced_totals([F(2)] * 3, [F(1)] * 3)
    show("Solan's family (L = 2, m = 1): a_j", a[0], 2)
    show("  A", A, 8)
    show("  q_j", q, [F(1, 2)] * 3)
    for n in (3, 4, 5):
        ell = ell_r_eta(n)[0]
        show(f"Gamma_{n}: q_j = 1 - 1/ell_n", balanced_totals([ell] * 3, [F(1)] * 3)[2], [1 - 1 / ell] * 3)
    show("q_j at Gamma_3", balanced_totals([F(31, 10)] * 3, [F(1)] * 3)[2][0], F(21, 31))
    show("q_j at Gamma_4", balanced_totals([F(61, 10)] * 3, [F(1)] * 3)[2][0], F(51, 61))
    show("A = 1 (L = m = 1): no balanced totals", balanced_totals([F(1)] * 3, [F(1)] * 3)[2] is None, True)
    rng = random.Random(1)
    ok = True
    for _ in range(200):
        a = [F(rng.randint(1, 40), rng.randint(1, 40)) for _ in range(3)]
        # rows of the equations x_j - x_{j+1}/a_j = 1, j = 0, 1, 2
        M = [[F(0)] * 3 for _ in range(3)]
        for j in range(3):
            M[j][j] += 1
            M[j][(j + 1) % 3] -= 1 / a[j]
        det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
               + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
        ok &= det == 1 - 1 / (a[0] * a[1] * a[2])
    show("determinant of the equations x_j - x_{j+1}/a_j = 1 equals 1 - 1/A (200 random a)", ok, True)
    print()


def part_prop1():
    print("Proposition 1: the special case")
    show("factor 1 + m_*/u_* with u_* = 3/10, m_* = 9/10", 1 + F(9, 10) / F(3, 10), 4)
    print()


def part_corollary1():
    print("Corollary 1: Solan's family G_eps (L = 2, m = 1, u = eps, pair loser -1), factor 1 + 1/eps")
    for eps in (F(1, 10), F(1, 4), F(3, 10), F(1, 2), F(9, 10)):
        game = solan_game(eps)
        other = solan_game(eps, all_three=F(7), never=F(5), outside_pair=F(3))
        values, ok = [], True
        for N in range(0, 6):
            rows = profile(3, (0, 1, 2), [geometric_masses(F(1, 2), 1 + 1 / eps, N)] * 3)
            value = regret(game, rows)
            if value != regret(other, rows):
                DIFFERENCES.append(f"Corollary 1, eps = {eps}, N = {N}: rewards that should not enter do")
            bound = eps * min(F(1, 2), (eps / (1 + eps)) ** N)
            values.append(value)
            if len(rows) > 3 * (N + 1) or value > bound:
                ok = False
                DIFFERENCES.append(f"Corollary 1, eps = {eps}, N = {N}")
        exact = all(v == eps * min(F(1, 2), (eps / (1 + eps)) ** N) for N, v in enumerate(values))
        print(f"  eps = {eps}: regret for N = 0..5: {fmt(values)}; period <= 3(N+1) and regret <= "
              f"eps*min{{1/2, (eps/(1+eps))^N}}: {'agrees' if ok else 'DIFFERS'} (equal to the bound: {exact})")
    print("  (G_eps as defined in the paper; with 7, 5, 3 in place of the rewards of three quitters, d_i and a player\n"
          "   outside a quitting pair, which the paper says do not enter, the regrets are the same)")
    eps, delta = F(1, 4), F(1, 10 ** 6)
    N = smallest_power(1 + 1 / eps, eps / delta)
    rows = profile(3, (0, 1, 2), [geometric_masses(F(1, 2), 1 + 1 / eps, N)] * 3)
    show("eps = 1/4, delta = 10^-6: N = ceil(log_5(eps/delta))", N)
    show_bound("  period", len(rows), 3 * N + 3)
    show_bound("  regret", regret(solan_game(eps), rows), delta)
    rows = profile(3, (0, 1, 2), [[F(1, 2)]] * 3)
    show("eps = 0 (the game of Flesch, Thuijsman and Vrieze), one date per block, probability 1/2: regret",
         regret(solan_game(F(0)), rows), 0)
    print()


def gamma4_one_tournament():
    """Gamma_4 for the tournament 0 -> 1 -> 2 -> 0, outsider 3 beaten by 0 and 1, 3 -> 2."""
    beats = {(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (3, 2)}
    return centre_game(4, beats, F(61, 10))


def part_remark3():
    print("Remark 3: equal steps at Gamma_4 (u = 1/4, q = 51/61)")
    q = F(51, 61)
    game = gamma4_one_tournament()
    for M in (1, 2, 5, 10):
        rows = profile(4, (0, 1, 2), [[q * k / M for k in range(1, M + 1)]] * 3)
        show_bound(f"equal increments of the mass, M = {M}: regret", regret(game, rows), F(1, 4) * q / M, ">=")
    show_bound("51/(244 eps) at eps = 10^-9", F(51, 244) * 10 ** 9, 2 * 10 ** 8, ">=")
    for eps in (F(3, 10), F(1, 10 ** 3), F(1, 10 ** 9)):
        N = smallest_N(F(3, 10), 4, eps)
        show(f"geometric subdivision, eps = {eps}: N + 1 = {N + 1} dates per block; "
             f"4^(N-1) <= (3/10)/eps, that is N + 1 <= log_4(u*/eps) + 2", F(4) ** (N - 1) <= F(3, 10) / eps, True)
    print()


def part_prop2():
    print("Proposition 2: lower bound with balanced totals (base rho = 1 + m/u = 5 at Gamma_n)")
    show("rho_j at Gamma_n", 1 + F(1) / F(1, 4), 5)
    ok = True
    for eps in (F(3, 10), F(1, 10), F(1, 10 ** 3), F(1, 10 ** 6), F(1, 10 ** 9), F(1, 10 ** 12)):
        N = smallest_N(F(3, 10), 4, eps)
        # 3(N+1) <= 3 log_4(3/(10 eps)) + 6  <=>  4^(N-1) <= 3/(10 eps)
        ok &= N == 0 or F(4) ** (N - 1) <= F(3, 10) / eps
    show("period 3(N+1) <= 3 log_4(3/(10 eps)) + 6 for eps = 3/10, 1/10, 10^-3, 10^-6, 10^-9, 10^-12", ok, True)
    q = F(51, 61)
    game = gamma4_one_tournament()
    rng = random.Random(2026)
    worst, tests = None, 0
    for _ in range(40):
        blocks = []
        for _j in range(3):
            M = rng.randint(1, 6)
            cuts = sorted({F(rng.randint(1, 999), 1000) * q for _ in range(M - 1)})
            blocks.append(cuts + [q])
        eps = regret(game, profile(4, (0, 1, 2), blocks))
        for masses in blocks:
            tests += 1
            ratio = F(5) ** len(masses) / (1 + q / eps)
            worst = ratio if worst is None else min(worst, ratio)
    show_bound(f"{tests} blocks of 40 balanced profiles at Gamma_4 with random masses: "
               f"smallest 5^M_j / (1 + m q/eps)", worst, 1, ">=")
    for k in (3, 6, 9):
        tol = F(1, 10 ** k)
        masses, c = [], F(0)
        while c < q:
            c = min(q, c + (c + tol * (1 - c)) / F(1, 4))
            masses.append(c)
        eps = regret(game, profile(4, (0, 1, 2), [masses] * 3))
        show_bound(f"Gamma_4, schedule c' = min(q, c + (m c + eps(1-c))/u) for 10^-{k}: "
                   f"{len(masses)} dates per block, regret", eps, tol)
        show_bound(f"  5^{len(masses)} against 1 + m q/eps", F(5) ** len(masses), 1 + q / eps, ">=")
    print()


def part_remark4():
    print("Remark 4: Gamma_3 (L = 31/10, m = 1, u = 1/4), one date per block")
    game = centre_game(3, {(0, 1), (1, 2), (2, 0)}, F(31, 10))
    q = F(21, 31)
    show("balanced totals", balanced_totals([F(31, 10)] * 3, [F(1)] * 3)[2][0], q)
    eps = regret(game, profile(3, (0, 1, 2), [[q]] * 3))
    show("totals 21/31: regret at every phase", eps, F(21, 124))
    show("  1 + q/eps (Proposition 2 with equality: 5^1)", 1 + q / eps, 5)
    rows = profile(3, (0, 1, 2), [[F(3, 5)]] * 3)
    Y, best, never = value_tables(game, rows)[0]
    # phases of player 0: 0 its own block, 1 the block of player 1 (whom 0 beats), 2 that of player 2
    show("totals 3/5: x, y, z", (Y[0], Y[1], Y[2]), (F(4, 65), F(2, 13), F(49, 26)))
    show("  x', y', z' (suprema over plans)", (best[0], best[1], best[2]), (F(6, 35), F(6, 35), F(27, 14)))
    show("  never quitting pays x', y', z'", (never[0], never[1], never[2]) == (best[0], best[1], best[2]), True)
    show("  regrets x'-x, y'-y, z'-z", (best[0] - Y[0], best[1] - Y[1], best[2] - Y[2]),
         (F(10, 91), F(8, 455), F(4, 91)))
    other = regret(game, rows)
    show("  regret at every phase (all players)", other, F(10, 91))
    show("  10/91 < 21/124", other < eps, True)
    show("  payoff of quitting at the opening of the block of the player it beats: (1/4)(3/5)",
         F(1, 4) * F(3, 5), F(3, 20))
    show("  2/13 > 3/20", F(2, 13) > F(3, 20), True)
    show("  (3/5)(31/10) in the equation for z'", F(3, 5) * F(31, 10), F(93, 50))
    show("  contraction factor (2/5)^2", F(2, 5) ** 2, F(4, 25))
    show("  1 + (21/31)(91/10)", 1 + q / other, F(2221, 310))
    show("  2221/310 > 7", F(2221, 310) > 7, True)
    NOT_STATED.append(("Remark 4 with the block total 3/5 in place of q: 1 + (3/5)(91/10)", 1 + F(3, 5) / other))
    print()


def part_theorem1():
    print("Theorem 1(b): constants of the proof")
    show("31/10 - 1/25 > 26/25", F(31, 10) - F(1, 25) > F(26, 25), True)
    show("largest eta_n/ell_n over n = 3..400", max(ell_r_eta(n)[2] / ell_r_eta(n)[0] for n in range(3, 401)),
         F(2, 155))
    show("2/155 < 1/75", F(2, 155) < F(1, 75), True)
    constant = F(74, 75) * F(24, 25) ** 2 / F(76, 75) ** 2
    show("(74/75)(24/25)^2/(76/75)^2", constant, F(7992, 9025))
    show("7992/9025 > 3/4", constant > F(3, 4), True)
    chain = True
    for n in range(3, 401):
        ell, r, eta = ell_r_eta(n)
        Lm, Lp, mm, mp = ell - eta, ell + eta, 1 - eta, 1 + eta
        alpha = mm / Lp
        chain &= eta <= F(1, 25) and eta <= 1 / (4 * ell) and Lm > mp
        chain &= Lm * alpha >= (1 - eta) * (1 - 2 * eta / ell) >= 1 - eta - 2 * eta / ell
        chain &= Lm * alpha ** 2 >= constant / ell
        chain &= (Lm * (alpha + alpha ** 2) - mp > F(3, 4) / ell - 2 * eta * (1 + 1 / ell)
                  >= F(3, 4) / ell - (1 + 1 / ell) / (2 * ell))
        chain &= F(3, 4) / ell - (1 + 1 / ell) / (2 * ell) == (F(1, 4) - 1 / (2 * ell)) / ell > 0
    show("every inequality of the proof, n = 3..400", chain, True)
    show("u* = 1/4 + eta_n, largest over n", max(F(1, 4) + ell_r_eta(n)[2] for n in range(3, 401)), F(29, 100))
    show("29/100 < 3/10", F(29, 100) < F(3, 10), True)
    show("m_* = 1 - eta_n, smallest over n", min(1 - ell_r_eta(n)[2] for n in range(3, 401)), F(24, 25))
    show("1 + (24/25)/(29/100)", 1 + F(24, 25) / F(29, 100), 1 + F(96, 29))
    show("  > 4", 1 + F(96, 29) > 4, True)
    print()


def part_remark5():
    print("Remark 5: the number L_-(alpha + alpha^2) - m_+ with eta = 1/25")
    for n, stated in ((5, F(60286, 5221225)), (6, F(-100514, 9211225))):
        ell, eta = ell_r_eta(n)[0], F(1, 25)
        alpha = (1 - eta) / (ell + eta)
        show(f"n = {n}", (ell - eta) * (alpha + alpha ** 2) - (1 + eta), stated)
    eta, ok = F(1, 25), True
    for n in range(6, 2001):
        ell = ell_r_eta(n)[0]
        alpha = (1 - eta) / (ell + eta)
        Lm = ell - eta
        ok &= Lm * alpha < 1 - eta and Lm * alpha ** 2 < (1 - eta) ** 2 / ell <= F(576, 625) * F(10, 121) < 2 * eta
        ok &= Lm * (alpha + alpha ** 2) - (1 + eta) < 0
    show("n = 6..2000: L_- alpha < 1 - eta, L_- alpha^2 < (1-eta)^2/ell_n <= (576/625)(10/121) < 2 eta, "
         "and the number is negative", ok, True)
    print()


def box_margins(n, box):
    """Margins of (T1), (T2), (T3) of Theorem A, and C, chi, kappa, for intervals box[name] = (lower, upper)."""
    Lm = box["L"][0]
    mm, mp = box["m"]
    um, up = box["u"]
    vm, vp = box["v"]
    tm, tp = box["t"]
    wm, wp = box["w"]
    assert mm > 0 and um > 0 and vm > 0 and tm > 0 and wm >= 0
    C = max(vp, tp)
    chi = (um + mm) / (um + mm + tp + wp)
    kappa = Lm + vm - (n - 2) * (up + mp)
    return (Lm * chi / (n - 2) - C, kappa - (n - 1) * C, Lm - (n - 2) * mp), C, chi, kappa


def corollary_b_box(n):
    return {"L": (F(3 * (n - 2)), 3 * (n - 2) + F(1, 5)), "m": (F(9, 10), F(11, 10)), "v": (F(9, 10), F(11, 10)),
            "t": (F(9, 10), F(11, 10)), "u": (F(1, 5), F(3, 10)), "w": (F(1, 50), F(1, 10))}


def paper_box(n):
    """The box (eq. box) of the proof of Theorem 1: every normalized reward within eta_n of Gamma_n."""
    ell, r, eta = ell_r_eta(n)
    centre = {"L": ell, "m": F(1), "v": F(1), "t": F(1), "u": F(1, 4), "w": F(3, 50)}
    return {k: (c - eta, c + eta) for k, c in centre.items()}


TABLE2 = {
    3: (F(1, 25), F(1963, 3850), F(61, 100), F(101, 50), F(111886, 616225)),
    4: (F(1, 25), F(3809, 7700), F(31, 25), F(199, 50), F(131086, 2356225)),
    5: (F(5, 182), F(684891, 1275274), F(3677, 1820), F(5451, 910), F(132464165, 3139028438)),
    6: (F(5, 242), F(180193, 322102), F(1688, 605), F(4838, 605), F(445030715, 13013039138)),
}


def part_table2():
    print("Table 2: margins of (T1), (T2), (T3) and of the outsider condition on the box of the proof of Theorem 1")
    for n in range(3, 7):
        ell, r, eta = ell_r_eta(n)
        T, C, chi, kappa = box_margins(n, paper_box(n))
        alpha = (1 - eta) / (ell + eta)
        bracket = (ell - eta) * (alpha + alpha ** 2) - (1 + eta)
        show(f"n = {n}: eta_n, (T1), (T2), (T3), L_-(alpha+alpha^2)-m_+", (eta,) + T + (bracket,), TABLE2[n])
    formulas = all(
        box_margins(n, paper_box(n))[1:] == (
            1 + ell_r_eta(n)[2], (125 - 200 * ell_r_eta(n)[2]) / 231,
            ell_r_eta(n)[0] + 1 - 2 * ell_r_eta(n)[2] - (n - 2) * (F(5, 4) + 2 * ell_r_eta(n)[2]))
        for n in range(3, 301))
    show("C = 1 + eta, chi = (125 - 200 eta)/231, kappa = ell + 1 - 2 eta - (n-2)(5/4 + 2 eta), n = 3..300",
         formulas, True)
    for n in range(3, 10):
        show(f"Corollary B box, n = {n}: margins", box_margins(n, corollary_b_box(n))[0],
             (F(77, 230), F(5 * n - 12, 10), F(19, 10) * (n - 2)))
    show("margins on the box of Theorem 1 at least those of Corollary B, n = 3..300",
         all(all(a >= b for a, b in zip(box_margins(n, paper_box(n))[0], box_margins(n, corollary_b_box(n))[0]))
             for n in range(3, 301)), True)
    show("the box of Theorem 1 lies inside the box of Corollary B, n = 3..300",
         all(all(corollary_b_box(n)[k][0] <= paper_box(n)[k][0] and paper_box(n)[k][1] <= corollary_b_box(n)[k][1]
                 for k in "Lmvtuw") for n in range(3, 301)), True)
    show("the two boxes have the same centre (the game Gamma_n)",
         all({k: (lo + hi) / 2 for k, (lo, hi) in corollary_b_box(n).items()}
             == {k: (lo + hi) / 2 for k, (lo, hi) in paper_box(n).items()} for n in range(3, 301)), True)
    show("for eta = 1/25 the w-interval equals [1/50, 1/10]", paper_box(4)["w"], (F(1, 50), F(1, 10)))
    show("w_- = 3/50 - eta >= 1/50 and d_i <= -1 + eta < 0, n = 3..300",
         all(F(3, 50) - ell_r_eta(n)[2] >= F(1, 50) and -1 + ell_r_eta(n)[2] < 0 for n in range(3, 301)), True)
    print()


def part_remark6():
    print("Remark 6: tournaments with a qualifying triangle (enumeration of all labelled tournaments)")
    stated_q = {4: 32, 5: 640}
    stated_a = {4: 32, 5: 704}
    for n in (3, 4, 5, 6):
        with_q = with_a = both = most = nsns = nsns_q = 0
        for beats in tournaments(n):
            tri = qualifying_triangles(n, beats)
            att = every_player_has_attacker(n, beats)
            most = max(most, len(tri))
            with_q += bool(tri)
            with_a += att
            both += bool(tri) and att
            if no_source_no_sink(n, beats):
                nsns += 1
                nsns_q += bool(tri)
        formula_q = 2 * comb(n, 3) * 4 ** (n - 3) * 2 ** comb(n - 3, 2)
        formula_a = 2 ** comb(n, 2) - n * 2 ** comb(n - 1, 2)
        show(f"n = {n}: largest number of qualifying triangles in one tournament", most, 1)
        show(f"n = {n}: with a qualifying triangle, enumeration against the formula", with_q, formula_q)
        show(f"n = {n}: every player has an attacker, enumeration against the formula", with_a, formula_a)
        if n == 6:
            NOT_STATED.append(("Remark 6, n = 6: with a qualifying triangle; every player has an attacker",
                               (with_q, with_a)))
        if n in stated_q:
            show(f"n = {n}: number with a qualifying triangle", with_q, stated_q[n])
            show(f"n = {n}: number in which every player has an attacker", with_a, stated_a[n])
        show(f"n = {n}: a qualifying triangle implies that every player has an attacker", both == with_q, True)
        show(f"n = {n}: (not in the paper) tournaments with no source and no sink: {nsns}; "
             f"of these, with a qualifying triangle", nsns_q)
    print("  For n = 4 the paper's definition (a directed triangle that beats every outsider at least twice)")
    print("  gives 32 tournaments; 24 of them have no source and no sink (the set used by triangle_profile.py and")
    print("  triangle_regret_check.py), and in the other 8 the outsider is beaten by all three players (a sink).")
    print()


def part_prop3():
    print("Proposition 3: exact regret at Gamma_n for every tournament with a qualifying triangle")
    for n in (3, 4, 5):
        ell = ell_r_eta(n)[0]
        q = 1 - 1 / ell
        cases = []
        for beats in tournaments(n):
            tri = qualifying_triangles(n, beats)
            if tri:
                cases.append((beats, tri[0]))
        for phi in (4,):
            for N in range(1, 9):
                found, lengths = set(), set()
                for beats, tri in cases:
                    rows = profile(n, tri, [geometric_masses(q, phi, N)] * 3)
                    lengths.add(len(rows))
                    found.add(regret(centre_game(n, beats, ell), rows))
                value = found.pop() if len(found) == 1 else sorted(found)
                show(f"n = {n}, all {len(cases)} tournaments, factor {phi}, N = {N}: period {fmt(sorted(lengths))} "
                     f"(paper: {3 * (N + 1)}); regret", value, F(1, 4) / F(phi) ** N)
                if lengths != {3 * (N + 1)}:
                    DIFFERENCES.append(f"Proposition 3 period, n = {n}, factor {phi}, N = {N}")
        found = set()
        for beats, tri in cases:
            rows = profile(n, tri, [geometric_masses(q, 4, 0)] * 3)
            found.add(regret(centre_game(n, beats, ell), rows))
        value = found.pop() if len(found) == 1 else sorted(found)
        show(f"n = {n}, all {len(cases)} tournaments, N = 0: regret (1/4)(1 - 1/ell_n)", value, F(1, 4) * (1 - 1 / ell))
    ell = F(61, 10)
    found = set()
    for beats in tournaments(4):
        tri = qualifying_triangles(4, beats)
        if tri:
            rows = profile(4, tri[0], [geometric_masses(1 - 1 / ell, 4, 15)] * 3)
            found.add((len(rows), regret(centre_game(4, beats, ell), rows)))
    show("Gamma_4, N = 15, all 32 tournaments: (period, regret)", sorted(found), [(48, F(1, 4294967296))])
    for N in range(1, 9):
        found = set()
        for beats in tournaments(4):
            tri = qualifying_triangles(4, beats)
            if tri:
                rows = profile(4, tri[0], [geometric_masses(1 - 1 / ell, 5, N)] * 3)
                found.add((len(rows), regret(centre_game(4, beats, ell), rows)))
        NOT_STATED.append((f"Gamma_4, factor 5, N = {N}, all 32 tournaments: (period, regret); (1/4)5^-N = "
                           f"{F(1, 4) / 5 ** N}", sorted(found)))
    show("4^-16", F(1, 4 ** 16), F(1, 4294967296))
    show("smallest q_j = 1 - 1/ell_n over n = 3..300", min(1 - 1 / ell_r_eta(n)[0] for n in range(3, 301)), F(21, 31))
    print()


def part_table3():
    print("Table 3: periods for regret at most eps at every phase")
    stated = {3: (18, 15, 15), 6: (33, 30, 27), 9: (48, 45, 39), 12: (63, 60, 54)}
    q = F(51, 61)
    for k in (3, 6, 9, 12):
        eps = F(1, 10 ** k)
        ball = 3 * (smallest_N(F(3, 10), 4, eps) + 1)
        four = 3 * (smallest_N(F(1, 4), 4, eps) + 1)
        five = 3 * (smallest_N(F(1, 4), 5, eps) + 1)
        lower = 3 * smallest_power(F(5), 1 + q / eps)
        show(f"eps = 10^-{k}: every game of the ball, Gamma_4 factor 4, lower bound", (ball, four, lower), stated[k])
        NOT_STATED.append((f"Table 3, eps = 10^-{k}: period at Gamma_4 with the factor 5", five))
    print("  (the Gamma_4 column uses the exact regret (1/4)4^-N of Proposition 3; every N here is at least 1)")
    print()


def main():
    part_radius()
    part_lemma1()
    part_prop1()
    part_corollary1()
    part_remark3()
    part_prop2()
    part_remark4()
    part_theorem1()
    part_remark5()
    part_table2()
    part_remark6()
    part_prop3()
    part_table3()
    print("Not stated in the paper (computed for information; not compared)")
    for label, value in NOT_STATED:
        print(f"  {label}: {fmt(value)}")
    print()
    if DIFFERENCES:
        print(f"{len(DIFFERENCES)} difference(s) from the paper: " + "; ".join(DIFFERENCES))
    else:
        print("All computed numbers agree with the values stated in the paper.")


if __name__ == "__main__":
    main()
