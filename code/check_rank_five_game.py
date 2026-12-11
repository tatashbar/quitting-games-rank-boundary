#!/usr/bin/env python3
"""Exact rational check of the nine-player rank-five game of Section 6 (Theorem 2).

Usage: python3 check_rank_five_game.py [--table]
With --table the complete exact data are printed as well (this is the file
rank_five_game_and_public_signal.json)."""
from fractions import Fraction as F
from itertools import product
import argparse
import json

actors = tuple(product(range(3), repeat=2))
n = len(actors)
N = (F(-1),) * n

def kernel(g, h):
    return tuple(tuple(F(0) if k == i else -h if k == (i + 1) % 3 else g
                       for i in range(3)) for k in range(3))

A = kernel(F(2), F(1))
B = kernel(F(3, 2), F(1, 2))
M = tuple(tuple(A[k][i] + B[l][j] for i, j in actors) for k, l in actors)

def rank(a):
    x = [list(row) for row in a]
    r = 0
    for j in range(len(x[0])):
        pivot = next((s for s in range(r, len(x)) if x[s][j]), None)
        if pivot is None:
            continue
        x[r], x[pivot] = x[pivot], x[r]
        x[r] = [v / x[r][j] for v in x[r]]
        for s in range(r + 1, len(x)):
            z = x[s][j]
            x[s] = [u - z * v for u, v in zip(x[s], x[r])]
        r += 1
    return r

assert rank(M) == 5
assert all(M[i][i] == 0 for i in range(n))
assert all(sum(M[k][i] for k in range(n)) == 6 for i in range(n))
reciprocal = [M[i][j] + M[j][i] for i in range(n) for j in range(i + 1, n)]
assert sorted(set(reciprocal)) == [1, 2]
harms = [{j for j in range(n) if M[j][i] < 0} for i in range(n)]
assert all(harms)
for i in range(n):
    reach = {i}
    for _ in range(n):
        reach |= {j for k in reach for j in harms[k]}
    assert len(reach) == n

def payoff(i, coalition):
    if not coalition:
        return N[i]
    if i in coalition:
        return F(0)
    if len(coalition) == 1:
        return M[i][next(iter(coalition))]
    return F(1)

coalitions = tuple(frozenset(i for i in range(n) if mask >> i & 1)
                   for mask in range(1 << n))
deletion_scores = []
for c in coalitions:
    if len(c) >= 2:
        total = sum(payoff(i, c - {i}) for i in c)
        assert total == (M[min(c)][max(c)] + M[max(c)][min(c)]
                         if len(c) == 2 else len(c))
        deletion_scores.append(total)
assert len(deletion_scores) == 502 and min(deletion_scores) == 1

# On the normalized block triangle each edge begins at e_{i+1}, the
# unique legal active zero is i, and raw length 1/h hits (g/h)e_{i-1}.
clock_factors = []
for C, g, h, prime in ((A, F(2), F(1), 2), (B, F(3, 2), F(1, 2), 3)):
    assert g - h == 1
    assert all(sum(C[k][i] for k in range(3)) == 1 for i in range(3))
    for i in range(3):
        start = tuple(F(k == (i + 1) % 3) for k in range(3))
        end = tuple(start[k] + C[k][i] / h for k in range(3))
        assert sum(end) == g / h
        assert end == tuple(g / h * (k == (i - 1) % 3) for k in range(3))
        zero = [j for j in range(3) if start[j] == 0]
        assert [j for j in zero if all(C[k][j] >= 0 for k in zero)] == [i]
    assert g / h == prime
    assert all(prime % d for d in range(2, prime))
    clock_factors.append(prime)
assert clock_factors[0] != clock_factors[1]
# One triangular traversal takes three equal edge times. Distinct-prime
# factors certify 3 log(2)/[3 log(3)] irrational by prime factorization.
periods = [f"3 log({p})" for p in clock_factors]

# Actual public cue (k,l): q(i,j)=(k+1,l+1); fraction p quits. If
# everyone waits, P is the independent product of two vertex lotteries.
p = F(1, 4)
V = tuple(tuple(F(k == i) + F(l == j) for i, j in actors) for k, l in actors)
emit = tuple(actors.index(((k + 1) % 3, (l + 1) % 3)) for k, l in actors)
P = []
for s, (k, l) in enumerate(actors):
    i, j = actors[emit[s]]
    a = tuple((F(k == u) - p * A[u][i]) / (1 - p) for u in range(3))
    b = tuple((F(l == v) - p * B[v][j]) / (1 - p) for v in range(3))
    assert a[k] == F(2, 3) and a[(k - 1) % 3] == F(1, 3)
    assert b[l] == F(5, 6) and b[(l - 1) % 3] == F(1, 6)
    P.append(tuple(a[u] * b[v] for u, v in actors))
    assert sum(P[-1]) == 1 and min(P[-1]) == 0
    assert V[s][emit[s]] == 0
    for pl in range(n):
        wait_next = sum(P[s][t] * V[t][pl] for t in range(n))
        assert V[s][pl] == p * M[pl][emit[s]] + (1 - p) * wait_next
        if pl == emit[s]:
            assert wait_next == 0
        else:
            assert V[s][pl] >= 0

# Under player i's forced Wait, if another player already emits at s,
# there is absorption probability at least p immediately. When i emits,
# all Wait for sure, and the next distinct emitter stops with prob. p.
minorization = min(p if emit[s] != i else
                   p * sum(P[s][t] for t in range(n) if emit[t] != i)
                   for s in range(n) for i in range(n))
assert minorization == F(1, 9)
assert min(p * sum(P[s][t] for t in range(n) if actors[t][0] != actors[s][0])
           for s in range(n)) == F(1, 12)

def string_matrix(x):
    return [[str(v) for v in row] for row in x]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", action="store_true", help="include all exact data")
    a = ap.parse_args()
    report = dict(status="PASS", actors=n, singleton_rank=rank(M),
                  reciprocal_min=str(min(reciprocal)),
                  joint_deletion_checks=len(deletion_scores),
                  joint_deletion_min=str(min(deletion_scores)),
                  symbolic_periods=periods, public_cues=n,
                  quit_probability=str(p),
                  exact_two_date_opponent_kill_min=str(minorization),
                  first_coordinate_only_kill_lower="1/12")
    if a.table:
        report.update(index_order=actors, singleton_matrix=string_matrix(M),
                      payoffs_by_mask=string_matrix([[payoff(i, c) for i in range(n)]
                                                     for c in coalitions]),
                      public_transition=string_matrix(P), public_emit=emit,
                      public_conditional_values=string_matrix(V))
    print(json.dumps(report, indent=2))
if __name__ == "__main__":
    main()

