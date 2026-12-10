#!/usr/bin/env python3
"""Exact ex-ante regret of a rational periodic independent quitting profile.

Input: {"game":{"payoffs":[null, ...], "never":[...]}, "period":[[...], ...]}.
Nonzero mask k pays game.payoffs[k]; vector entries are in player-bit order.
Ints or integer/fraction strings only. Output reports all starting phases;
deviators need not be periodic. The tool verifies a specified strategy, not
existence or nonexistence for an unrestricted game.
"""
import argparse
from fractions import Fraction
from math import prod
import json
import re
import sys

ZERO = Fraction(0)
ONE = Fraction(1)
EXACT_TOKEN = re.compile(r"[+-]?[0-9]+(?:/[0-9]+)?")

def _exact(value, field):
    if type(value) is int:
        return Fraction(value)
    if isinstance(value, str) and EXACT_TOKEN.fullmatch(value):
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError):
            pass
    raise ValueError(f"{field}: expected an integer or exact rational string")

def _vector(raw, n, field):
    if not isinstance(raw, list) or len(raw) != n:
        raise ValueError(f"{field}: expected an array of {n} entries")
    return tuple(_exact(x, f"{field}[{j}]") for j, x in enumerate(raw))

def _read_input(document):
    if not isinstance(document, dict) or not isinstance(document.get("game"), dict):
        raise ValueError("expected an object containing game and period")
    game = document["game"]
    raw_never = game.get("never")
    if not isinstance(raw_never, list) or not 1 <= len(raw_never) <= 20:
        raise ValueError("game.never: expected a nonempty array for up to 20 players")
    n = len(raw_never)
    never = _vector(raw_never, n, "game.never")
    raw_payoffs = game.get("payoffs")
    if not isinstance(raw_payoffs, list) or len(raw_payoffs) != 1 << n:
        raise ValueError(f"game.payoffs: expected exactly {1 << n} entries")
    if raw_payoffs[0] is not None:
        raise ValueError("game.payoffs[0] must be null; Never is separate")
    payoffs = [None] + [
        _vector(raw_payoffs[mask], n, f"game.payoffs[{mask}]")
        for mask in range(1, 1 << n)
    ]
    raw_period = document.get("period")
    if not isinstance(raw_period, list) or not raw_period:
        raise ValueError("period: expected a nonempty array of probability rows")
    period = []
    for t, raw in enumerate(raw_period):
        row = _vector(raw, n, f"period[{t}]")
        for i, p in enumerate(row):
            if not ZERO <= p <= ONE:
                raise ValueError(f"period[{t}][{i}]: probability outside [0,1]")
        period.append(row)
    return payoffs, never, period

def _phase_coefficients(payoffs, p):
    """Return (Q, B, W, G, S): quit now, opponent reward/survival, and honest reward/survival."""
    n = len(p)
    honest_survival = prod((ONE - x for x in p), start=ONE)
    coefficients = []
    for i in range(n):
        bit = 1 << i
        others = tuple(j for j in range(n) if i != j)
        # Enumerate opposing subsets of the full opposing mask without dividing
        # by p_i or 1-p_i; zeros and certain quitters need no separate cases here.
        full_opp_mask = ((1 << n) - 1) ^ bit
        mask = full_opp_mask
        quit_now = absorbed_continue = ZERO
        while True:
            probability = prod(
                (p[j] if mask & (1 << j) else ONE - p[j] for j in others),
                start=ONE,
            )
            if probability:
                quit_now += probability * payoffs[mask | bit][i]
                if mask:
                    absorbed_continue += probability * payoffs[mask][i]
            if mask == 0:
                # For the empty mask probability may be zero.
                opponent_survival = probability
                break
            mask = (mask - 1) & full_opp_mask
        honest_reward = p[i] * quit_now + (ONE - p[i]) * absorbed_continue
        coefficients.append((quit_now, absorbed_continue, opponent_survival,
                             honest_reward, honest_survival))
    return coefficients

def _solve_player(rows, never):
    # Sum each kind of absorbed reward over the first cycle with original
    # survival weights. In parallel, enumerate all first-cycle pure stops.
    w = s = ONE
    b = g = ZERO
    best_finite_stop = None
    for q_t, b_t, w_t, g_t, s_t in rows:
        stop_here = b + w * q_t
        if best_finite_stop is None or stop_here > best_finite_stop:
            best_finite_stop = stop_here
        b += w * b_t
        w *= w_t
        g += s * g_t
        s *= s_t

    # When w < 1, after k opponent cycles pure stop r gives
    # never_value + w**k*(first_cycle_stop_r - never_value).
    # When w == 1 there are no opponent quits; delay by cycles changes nothing.
    # This covers w == 0 directly: later cycles then never change a payoff.
    never_value = never if w == ONE else b / (ONE - w)
    honest_at_zero = never if s == ONE else g / (ONE - s)
    best_at_zero = max(best_finite_stop, never_value)

    # Continue from the last phase back to phase zero. Arbitrary deterministic
    # stopping splits into Quit now or Continue now then an optimal timing,
    # so the optimum obeys the Bellman max even at unreachable honest phases.
    honest = [honest_at_zero] * len(rows)
    best = [best_at_zero] * len(rows)
    for t in range(len(rows) - 1, 0, -1):
        q_t, b_t, w_t, g_t, s_t = rows[t]
        next_t = (t + 1) % len(rows)
        honest[t] = g_t + s_t * honest[next_t]
        best[t] = max(q_t, b_t + w_t * best[next_t])
    return honest, best

def verify_periodic(document):
    """Return phase-major Fraction matrices and initial/all-phase regret maxima."""
    payoffs, never, period = _read_input(document)
    per_phase = [_phase_coefficients(payoffs, row) for row in period]
    honest_by_player = []
    best_by_player = []
    for i, d_i in enumerate(never):
        honest_i, best_i = _solve_player([row[i] for row in per_phase], d_i)
        honest_by_player.append(honest_i)
        best_by_player.append(best_i)
    honest = [list(row) for row in zip(*honest_by_player)]
    best = [list(row) for row in zip(*best_by_player)]
    regret = [[b_i - h_i for h_i, b_i in zip(h, b)] for h, b in zip(honest, best)]
    phase_worst = [max(row) for row in regret]
    return {
        "honest": honest,
        "best_response": best,
        "regret": regret,
        "phase_max_regret": phase_worst,
        "initial_max_regret": phase_worst[0],
        "all_phase_max_regret": max(phase_worst),
    }

verify = verify_periodic

def _unique_members(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON member: {key}")
        result[key] = value
    return result

def _invalid_number(token):
    raise ValueError(f"{token}: use an integer or a quoted rational; no decimal floats")

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", help="JSON input path, or - for standard input")
    args = parser.parse_args(argv)
    parse_options = dict(object_pairs_hook=_unique_members, parse_float=_invalid_number,
                         parse_constant=_invalid_number)
    try:
        if args.fixture == "-":
            data = json.load(sys.stdin, **parse_options)
        else:
            with open(args.fixture, encoding="utf-8") as handle:
                data = json.load(handle, **parse_options)
        result = verify_periodic(data)
        print(json.dumps(result, default=str, indent=2))
    except (OSError, ValueError) as exc:
        parser.exit(2, f"periodic_regret: {exc}\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
