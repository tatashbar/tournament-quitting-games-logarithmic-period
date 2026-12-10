#!/usr/bin/env python3
"""Construct exact rational tournament-triangle approximate profiles (stdlib)."""
import argparse
from fractions import Fraction as Q
from itertools import combinations, product
import json


def tournament(n):
    """A qualifying directed triangle and any tournament on outsiders."""
    edges = {(0, 1), (1, 2), (2, 0)}
    for k in range(3, n):
        edges |= {(k, 0), (1, k), (2, k)}
    edges.update(combinations(range(3, n), 2))
    return edges


def classify_triangles(n, edges):
    """Return qualifying directed cycles, with their least vertex first."""
    assert all(((i, j) in edges) != ((j, i) in edges)
               for i, j in combinations(range(n), 2))
    result = []
    for i, j, k in combinations(range(n), 3):
        if ((i, j) in edges and (j, k) in edges and (k, i) in edges):
            triangle = (i, j, k)
        elif ((i, k) in edges and (k, j) in edges and (j, i) in edges):
            triangle = (i, k, j)
        else:
            continue
        if all(sum((a, b) in edges for a in triangle) >= 2
               for b in range(n) if b not in triangle):
            result.append(triangle)
    return result


def enumerate_four():
    pairs = list(combinations(range(4), 2))
    result = []
    for digits in product((0, 1), repeat=len(pairs)):
        edges = {edge[::-1] if reverse else edge
                 for edge, reverse in zip(pairs, digits)}
        affected = all(any(a == i for a, b in edges)
                       and any(b == i for a, b in edges) for i in range(4))
        if not affected:
            continue
        found = classify_triangles(4, edges)
        assert len(found) == 1
        result.append({"orientation_bits": "".join(map(str, digits)),
                       "triangle": list(found[0])})
    assert len(result) == 24
    return {"all_orientations": 2**len(pairs),
            "valid_orientations": len(result),
            "pairs_in_bit_order": pairs, "valid": result}


def center(n, edges, ell):
    """Row zero here is the raw Never vector, not a stage continuation."""
    rows = [[Q(-1)] * n]
    for mask in range(1, 1 << n):
        active = [i for i in range(n) if (mask >> i) & 1]
        k = len(active)
        if k == 1:
            j, = active
            rows.append([Q(0) if i == j else
                         ell if (j, i) in edges else Q(-1)
                         for i in range(n)])
        elif k == 2:
            a, b = active
            winner, loser = (a, b) if (a, b) in edges else (b, a)
            rows.append([Q(1, 4) if i == winner else
                         Q(-1) if i == loser else Q(3, 50)
                         for i in range(n)])
        else:
            rows.append([Q(-1) if i in active else Q(3, 50)
                         for i in range(n)])
    return rows


def perturb(rows, radius, mode):
    """Two deterministic, correlated boundary patterns, not random sampling."""
    if mode == "center":
        return [row[:] for row in rows]
    if mode == "parity":
        return [[x + radius * (1 if (m ^ (i+1)).bit_count() % 2 else -1)
                 for i, x in enumerate(r)] for m, r in enumerate(rows)]
    if mode == "moment":
        return [[x + radius * Q(((m+1)*(i+3)+m*i) % 9 - 4, 4)
                 for i, x in enumerate(r)] for m, r in enumerate(rows)]
    raise ValueError("unknown payoff variation")


def normalize(raw):
    n = len(raw[0])
    solo = [raw[1 << i][i] for i in range(n)]
    return [[v - solo[i] for i, v in enumerate(row)] for row in raw]


def neighborhood(n):
    ell = 3*(n-2) + Q(1, 10)
    radius = min(Q(1, 50), 1/(8*ell))
    eta = 2*radius
    lo, hi, mlo, mhi = ell-eta, ell+eta, 1-eta, 1+eta
    alpha = mlo / hi
    outsider = lo*(alpha+alpha**2) - mhi
    # The uniform comparison in the paper; the first guard is stricter.
    assert ell > 3 and eta <= Q(1, 25) and eta/ell <= Q(1, 75)
    assert lo > mhi and outsider > (Q(1, 4)-1/(2*ell))/ell > 0
    C, chi = Q(11, 10), Q(11, 23)
    exact_L = 3*(n-2)
    K = exact_L + Q(9, 10) - Q(7, 5)*(n-2)
    exact_margins = (exact_L*chi/(n-2)-C, K-(n-1)*C,
                     exact_L-(n-2)*Q(11, 10))
    assert exact_margins == (Q(77, 230), Q(5*n-12, 10), Q(19*(n-2), 10))
    assert min(exact_margins) > 0
    return ell, radius, outsider, exact_margins


def check_containment(n, edges, base, raw, radius, payoffs):
    """Exact box membership of one example payoff table, whatever the numeric type of its entries."""
    assert all(abs(x-y) <= radius for rr, bb in zip(raw, base)
               for x, y in zip(rr, bb))
    assert all(x < 0 for x in payoffs[0])
    lo, hi = 3*(n-2), 3*(n-2)+1
    for mask in range(1, 1 << n):
        size = mask.bit_count()
        for i, v in enumerate(payoffs[mask]):
            if size == 1:
                j = mask.bit_length()-1
                if i == j:
                    assert v == 0
                elif (j, i) in edges:
                    assert lo <= v <= hi
                else:
                    assert -Q(11, 10) <= v <= -Q(9, 10)
            elif not (mask >> i) & 1:
                assert Q(1, 50) <= v <= Q(1, 10)
            elif size == 2:
                j = (mask ^ (1 << i)).bit_length()-1
                if (i, j) in edges:
                    assert Q(1, 5) <= v <= Q(3, 10)
                else:
                    assert -Q(11, 10) <= v <= -Q(9, 10)
            else:
                assert -Q(11, 10) <= v <= -Q(9, 10)


def triangle_aggregates(payoffs, triangle):
    """Return q and honest block-boundary payoffs, in chronological order."""
    if len(triangle) != 3 or len(set(triangle)) != 3:
        raise ValueError("choose three distinct triangle actors")
    n = len(payoffs[0])
    L = [payoffs[1 << triangle[(i-1)%3]][actor]
         for i, actor in enumerate(triangle)]
    m = [-payoffs[1 << triangle[(i+1)%3]][actor]
         for i, actor in enumerate(triangle)]
    if min(L+m) <= 0:
        raise ValueError("required singleton signs do not hold")
    a = [L[(i-1)%3]/m[(i-1)%3] for i in range(3)]
    A = a[0]*a[1]*a[2]
    if A <= 1:
        raise ValueError("the ratio product must exceed one")
    q = [(1-1/A)/(1+1/a[i]+1/(a[i]*a[(i+1)%3])) for i in range(3)]
    s = [1-x for x in q]
    assert all(0 < x < 1 for x in q)
    assert all(q[i]/s[i] == a[i]*q[(i+1)%3] for i in range(3))
    assert all(m[i]*q[(i+1)%3] == L[i]*s[(i+1)%3]*q[(i-1)%3]
               for i in range(3))
    boundary = []
    for j in range(3):
        absorb, surv = [Q(0)]*n, Q(1)
        for k in range(3):
            idx = (j+k)%3
            for i in range(n):
                absorb[i] += surv*q[idx]*payoffs[1 << triangle[idx]][i]
            surv *= s[idx]
        boundary.append([v/(1-surv) for v in absorb])
    for i, actor in enumerate(triangle):
        assert boundary[i][actor] == boundary[(i+1)%3][actor] == 0
        assert boundary[(i-1)%3][actor] == L[i]*q[(i-1)%3]
    if any(x < 0 for row in boundary for x in row):
        raise ValueError("the finite outsider boundary test fails")
    return q, boundary


def geometric_period(n, triangle, q, N):
    """Only the first microstage of each block can have positive defect."""
    if N < 0:
        raise ValueError("N must be nonnegative")
    period, blocks = [], []
    for j, actor in enumerate(triangle):
        start = len(period)
        c0 = Q(0)
        while c0 < q[j]:
            c1 = min(q[j], 4*c0 if c0 else Q(1, 4**N))
            hazard = (c1-c0)/(1-c0)
            row = [Q(0)]*n
            row[actor] = hazard
            assert 0 < hazard < 1
            period.append(row)
            c0 = c1
        stop = len(period)
        surv = Q(1)
        for row in period[start:stop]:
            surv *= 1-row[actor]
        assert 1-surv == q[j] and stop-start <= N+1
        blocks.append({"actor": actor, "start": start, "stop": stop,
                       "aggregate": q[j]})
    return period, blocks


def example(n, mode, N):
    edges = tournament(n)
    triangle = (0, 1, 2)
    assert triangle in classify_triangles(n, edges)
    ell, radius, outsider, margins = neighborhood(n)
    base = center(n, edges, ell)
    raw = perturb(base, radius, mode)
    payoffs = normalize(raw)
    check_containment(n, edges, base, raw, radius, payoffs)
    q, boundary = triangle_aggregates(payoffs, triangle)
    period, blocks = geometric_period(n, triangle, q, N)
    bound = Q(3, 10) / 4**N
    return {"name": f"n{n}-{mode}-N{N}", "n": n, "N": N,
            "edges": sorted(edges), "triangle": triangle,
            "payoffs": [[Q(0)]*n]+payoffs[1:], "never": payoffs[0],
            "raw_payoffs_with_never_at_zero": raw,
            "raw_radius": radius, "ell": ell,
            "outsider_margin": outsider, "exact_margins": margins,
            "aggregate": q, "boundary": boundary,
            "period": period, "blocks": blocks, "bound": bound}


def min_exponent(eps):
    if eps <= 0:
        raise ValueError("a positive tolerance is required")
    N, e = 0, Q(3, 10)
    while e > eps:
        N, e = N+1, e/4
    return N


def setup():
    epsilons = (Q(1, 10**9), Q(1, 10**12))
    rates = [(str(eps), min_exponent(eps)) for eps in epsilons]
    assert rates == [("1/1000000000", 15), ("1/1000000000000", 20)]
    return {"format": "triangle-examples-v1", "four_count": enumerate_four(),
            "tolerance_examples": [{"epsilon": e, "N": N, "period_upper": 3*(N+1)}
                                   for e, N in rates]}


def fraction_string(obj):
    if isinstance(obj, Q):
        return str(obj)
    raise TypeError(f"cannot serialize {type(obj).__name__}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, help="single game size, at least three")
    ap.add_argument("--N", type=int, help="single nonnegative refinement exponent")
    ap.add_argument("--mode", choices=("center", "parity", "moment"))
    args = ap.parse_args()
    if args.n is not None and args.n < 3:
        ap.error("--n must be at least three")
    if args.N is not None and args.N < 0:
        ap.error("--N must be nonnegative")
    ns = (args.n,) if args.n is not None else (3, 4, 5, 7)
    Ns = (args.N,) if args.N is not None else (5, 15)
    modes = (args.mode,) if args.mode else ("center", "parity", "moment")
    output = setup()
    output["examples"] = [example(n,m,N) for n,m,N in product(ns,modes,Ns)]
    print(json.dumps(output, default=fraction_string, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
