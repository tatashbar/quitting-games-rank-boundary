#!/usr/bin/env python3
"""Second exact check of the rational nine-player game of Section 6
(Theorem 2) of "The Rank Boundary for Periodic Equilibrium in Quitting Games".

Usage: python3 check_independently.py [rank_five_game_and_public_signal.json] [M]

Everything is computed with Python Fractions and exact comparisons.
The program reads the data file and
  1. rebuilds the payoff table (512 coalition rows) from the words of
     Section 6.1 and compares it entry by entry with the file;
  2. checks membership in the class of Theorem 1 (normalisation, reciprocal
     sums, a negative entry in every singleton column, two-person quits pay
     each quitter at most 0, one strongly connected harm graph, rank five by
     fraction-free elimination) and further facts used in the proofs;
  3. follows the boundary path of Section 6.2 in the nine raw coordinates,
     choosing at each point the unique legal active player and running each
     leg to its first exit, checks the two clocks (label changes of the first
     index exactly at powers of 2, of the second exactly at powers of 3), and
     checks every Bellman condition of the ordinary calendar of Section 6.3 on
     a finite window of dates;
  4. repeats the first segment of that calendar with normalised length
     3 m log 2 (m = 1, ..., M, default M = 12) as a periodic ordinary profile
     and computes its exact initial regret against every unilateral stopping
     deviation (policy iteration), compared with the bound 4 B0 e^(-2T/3)
     of Proposition 8.1;
  5. rebuilds the nine-state public signal of Section 6.4 and computes the
     truthful values and the best deviation value of every player from every
     state by exact policy iteration (regret 0 everywhere), and the two-date
     opponent quitting probability.
"""
import json
import sys
from fractions import Fraction as Fr

PATH = sys.argv[1] if len(sys.argv) > 1 else "rank_five_game_and_public_signal.json"
MMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 12
data = json.load(open(PATH, encoding="utf-8"))
fr = lambda s: Fr(s)
n = 9
pairs = [(t // 3, t % 3) for t in range(n)]
idx = {pq: t for t, pq in enumerate(pairs)}


def cyc(g, h):
    """C(g,h): column i pays 0 to i, -h to i+1 and g to i-1 (rows = recipients)."""
    c = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        c[(i + 1) % 3][i] = -h
        c[(i - 1) % 3][i] = g
    return c


A = cyc(Fr(2), Fr(1))
D = cyc(Fr(3, 2), Fr(1, 2))
M = [[A[k][i] + D[l][j] for (i, j) in pairs] for (k, l) in pairs]  # M[recipient][quitter]

# ---------------------------------------------------------------- 1. the table
assert [tuple(x) for x in data["index_order"]] == pairs
Mf = [[fr(x) for x in row] for row in data["singleton_matrix"]]
assert Mf == M, "singleton matrix differs from Table 1"
rows = [[fr(x) for x in row] for row in data["payoffs_by_mask"]]
assert len(rows) == 512
for mask in range(512):
    Q = [t for t in range(n) if mask >> t & 1]
    if not Q:
        want = [Fr(-1)] * n
    elif len(Q) == 1:
        want = [M[r][Q[0]] for r in range(n)]
    else:
        want = [Fr(0) if r in Q else Fr(1) for r in range(n)]
    assert rows[mask] == want, ("table row", mask)
R = lambda r, Q: rows[sum(1 << t for t in Q)][r]  # payoff of r if exactly Q quits
print("table: 512 coalition rows (Never, 9 singletons, 502 larger) equal the rebuild from Section 6.1")

# ---------------------------------------------------------------- 2. the class
assert all(R(i, [i]) == 0 for i in range(n))
recip = {}
for i in range(n):
    for j in range(i + 1, n):
        s = M[i][j] + M[j][i]
        nd = (pairs[i][0] != pairs[j][0]) + (pairs[i][1] != pairs[j][1])
        assert s == nd > 0
        recip[(i, j)] = s
assert all(any(M[r][c] < 0 for r in range(n)) for c in range(n))
assert all(R(i, [i, j]) <= 0 and R(j, [i, j]) <= 0 for i in range(n) for j in range(n) if i != j)
# quitters receive 0 in every terminal coalition (immediate Quit always pays 0)
assert all(rows[m][t] == 0 for m in range(1, 512) for t in range(n) if m >> t & 1)


def reach(adj, s):
    seen, st = {s}, [s]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                st.append(y)
    return seen


harm = {j: [i for i in range(n) if M[i][j] < 0] for j in range(n)}  # arrow j -> i
back = {i: [j for j in range(n) if M[i][j] < 0] for i in range(n)}
assert reach(harm, 0) == set(range(n)) == reach(back, 0)  # one strongly connected component


def bareiss_rank(mat):
    a = [[int(2 * x) for x in row] for row in mat]
    assert all(2 * x == int(2 * x) for row in mat for x in row)
    m_, k_ = len(a), len(a[0])
    r, prev = 0, 1
    for c in range(k_):
        piv = next((s for s in range(r, m_) if a[s][c]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        for s in range(r + 1, m_):
            for t in range(c + 1, k_):
                a[s][t] = (a[r][c] * a[s][t] - a[s][c] * a[r][t]) // prev
            a[s][c] = 0
        prev = a[r][c]
        r += 1
    return r


rk = bareiss_rank(M)
assert rk == 5
# every column is additively separable, w_kl = a_k + b_l (the five-dimensional lift),
# with common sum L = (column sum)/6 = 1
for c in range(n):
    w = [M[r][c] for r in range(n)]
    for (k, l) in pairs:
        assert w[idx[(k, l)]] - w[idx[(k, 0)]] - w[idx[(0, l)]] + w[idx[(0, 0)]] == 0
    assert sum(w) == 6
# A_{k+1} = 2e_k - e_{k-1} and D_{l+1} = (3e_l - e_{l-1})/2 (Section 6.4)
for k in range(3):
    assert [A[u][(k + 1) % 3] for u in range(3)] == [2 * (u == k) - (u == (k - 1) % 3) for u in range(3)]
    assert [D[u][(k + 1) % 3] for u in range(3)] == [Fr(3 * (u == k) - (u == (k - 1) % 3), 2) for u in range(3)]
B0 = max(abs(x) for row in rows for x in row)
assert B0 <= 4
assert all(min(M[r][c] for r in range(n)) <= Fr(-1, 2) for c in range(n))
# deletion sums of Lemma 6.1 (used in Lemma 7.1(c)): for every coalition of size >= 2, the sum over its
# quitters of the payoff when that quitter alone waits is the reciprocal sum (size 2)
# or the size (>= 3); in all cases at least 1
dels = []
for mask in range(512):
    Q = [t for t in range(n) if mask >> t & 1]
    if len(Q) >= 2:
        s = sum(R(i, [t for t in Q if t != i]) for i in Q)
        assert s == (recip[tuple(Q)] if len(Q) == 2 else len(Q))
        dels.append(s)
rset = ", ".join(str(x) for x in sorted(set(recip.values())))
print(f"class: diagonal 0; reciprocal sums in {{{rset}}} (1 if one index differs, 2 if both);"
      f" every singleton column has an entry <= -1/2; two-person quits pay each quitter 0;"
      f" harm graph strongly connected; rank {rk}; max |payoff| = {B0} <= 4;"
      f" {len(dels)} deletion sums, minimum {min(dels)}")

# ------------------------------------------- 3. boundary path and ordinary calendar
sig = lambda w: sum(w) / 6


def legal(w, c):
    if w[c] != 0:
        return False
    return all(M[z][c] >= 0 for z in range(n) if w[z] == 0)


def next_actor(w):
    cand = [c for c in range(n) if legal(w, c)]
    assert len(cand) == 1, ("legal actors", cand)
    return cand[0]


def path(w0, s_top):
    """Legs (s_start, s_end, actor, w_start, w_end) from w0 until common sum s_top."""
    legs, w = [], list(w0)
    while sig(w) < s_top:
        c = next_actor(w)
        col = [M[r][c] for r in range(n)]
        t = min(w[z] / -col[z] for z in range(n) if col[z] < 0)
        t = min(t, (s_top - sig(w)) / (sum(col) / 6))
        assert t > 0
        w1 = [w[z] + t * col[z] for z in range(n)]
        assert min(w1) >= 0
        legs.append((sig(w), sig(w1), c, w, w1))
        w = w1
    return legs


def is_power(x, b):
    if x <= 0:
        return False
    while x >= b:
        x /= b
    while x < 1:
        x *= b
    return x == 1


w0 = [Fr((k == 1) + (l == 1)) for (k, l) in pairs]   # a = e_1, b = e_1, common sum 1
KTOP = 40
legs = path(w0, Fr(2) ** KTOP)
nA = nD = 0
for (s0, s1, c, _, _), (_, _, c2, _, _) in zip(legs, legs[1:]):
    (i, j), (i2, j2) = pairs[c], pairs[c2]
    assert (i2 != i) == is_power(s1, 2) and (j2 != j) == is_power(s1, 3)
    assert i2 in (i, (i + 1) % 3) and j2 in (j, (j + 1) % 3)
    nA += i2 != i
    nD += j2 != j
assert all(is_power(s1, 2) or is_power(s1, 3) for (_, s1, _, _, _) in legs[:-1])
print(f"boundary path: {len(legs)} legs from common sum 1 to 2^{KTOP}, a unique legal active player at"
      f" every point; first index advances by 1 exactly at powers of 2 ({nA} times), second index exactly"
      f" at powers of 3 ({nD} times): normalised block periods 3 log 2 and 3 log 3")

# calendar: dates are the legs read backwards; hazard alpha = 1 - s_start/s_end
cal = [(1 - s0 / s1, c, [x / s1 for x in w1], [x / s0 for x in w0_])
       for (s0, s1, c, w0_, w1) in reversed(legs)]
for alpha, c, u_now, u_next in cal:
    assert 0 < alpha < 1
    for r in range(n):
        assert u_now[r] == alpha * M[r][c] + (1 - alpha) * u_next[r]          # truthful recursion
        assert u_now[r] >= 0 and u_next[r] >= 0
        quit_value = R(r, [r]) if r == c else alpha * R(r, [r, c]) + (1 - alpha) * R(r, [r])
        assert quit_value == 0 <= u_now[r]
    assert u_now[c] == 0 and u_next[c] == 0                                     # active player
for k in range(len(cal) - 1):
    assert cal[k][3] == cal[k + 1][2]
states = [tuple(x[2]) for x in cal]
assert len(set(states)) == len(states)
# opponents' survival through any three consecutive first-index edges is at most 1/4
three = []
for e in range(nA - 2):
    lo, hi = Fr(2) ** e, Fr(2) ** (e + 3)
    for i in range(n):
        surv = Fr(1)
        for (s0, s1, c, _, _) in legs:
            if lo <= s0 and s1 <= hi and c != i:
                surv *= s0 / s1
        three.append(surv)
print(f"ordinary calendar ({len(cal)} dates, common sum 2^{KTOP} down to 1): truthful recursion, active"
      f" value 0 now and after Wait, all values >= 0, Quit pays 0; no normalised state repeats;"
      f" opponents' survival over three first-index edges at most {max(three)}")


# ----------------------------------- 4. periodic repetition of the first segment
def sci_up(x, d=6):
    """Decimal upper bound of x > 0 with d significant digits."""
    if x == 0:
        return "0"
    e = 0
    while Fr(10) ** e > x:
        e -= 1
    while Fr(10) ** (e + 1) <= x:
        e += 1
    q = x / Fr(10) ** (e - d + 1)
    m_ = -(-q.numerator // q.denominator)
    if m_ >= 10 ** d:
        m_ //= 10
        e += 1
        m_ += 1
    s = str(m_)
    return f"{s[0]}.{s[1:]}e{e}"


def periodic_values(dates, i):
    """Truthful value V_i(0) and best deviation value U_i(0) for a periodic ordinary
    profile; dates = list of (alpha, actor). Exact policy iteration on the phases."""
    H = len(dates)
    wv, beta, quit = [], [], []
    for alpha, c in dates:
        if c == i:
            wv.append(Fr(0))
            beta.append(Fr(1))
            quit.append(R(i, [i]))
        else:
            wv.append(alpha * M[i][c])
            beta.append(1 - alpha)
            quit.append(alpha * R(i, [i, c]) + (1 - alpha) * R(i, [i]))
    prod = Fr(1)
    for b in beta:
        prod *= b
    assert prod < 1

    def solve(stop):
        # value at phase t under policy stop (set of phases where i quits)
        U = [None] * H
        if not stop:
            acc, pr = Fr(0), Fr(1)
            for t in range(H):
                acc += pr * wv[t]
                pr *= beta[t]
            U[0] = acc / (1 - pr)
            # fill the rest backwards from U[0] = U[H]
            nxt = U[0]
            for t in range(H - 1, 0, -1):
                U[t] = wv[t] + beta[t] * nxt
                nxt = U[t]
            return U
        start = max(stop)
        nxt = quit[start]
        U[start] = nxt
        for k in range(1, H):
            t = (start - k) % H
            U[t] = quit[t] if t in stop else wv[t] + beta[t] * nxt
            nxt = U[t]
        return U

    # truthful value: at every date the actor c quits with probability alpha
    acc, pr = Fr(0), Fr(1)
    for alpha, c in dates:
        acc += pr * alpha * R(i, [c])
        pr *= 1 - alpha
    truth0 = acc / (1 - pr)
    stop = set(range(H))
    while True:
        U = solve(stop)
        new = {t for t in range(H) if quit[t] >= wv[t] + beta[t] * U[(t + 1) % H]}
        if new == stop:
            break
        stop = new
    for t in range(H):
        cont = wv[t] + beta[t] * U[(t + 1) % H]
        assert U[t] >= quit[t] and U[t] >= cont and U[t] in (quit[t], cont)
    return truth0, U[0]


print("periodic repetition of the first calendar segment of normalised length 3 m log 2:")
for m in range(1, MMAX + 1):
    seg = path(w0, Fr(2) ** (3 * m))
    dates = [(1 - s0 / s1, c) for (s0, s1, c, _, _) in reversed(seg)]
    regs = []
    for i in range(n):
        V0, U0 = periodic_values(dates, i)
        assert U0 >= V0
        regs.append(U0 - V0)
    reg = max(regs)
    bound = 4 * 4 * Fr(1, 4) ** m           # 4 B0 e^(-2T/3), B0 = 4, T = 3 m log 2
    assert reg <= bound
    print(f"  m={m}: period {len(dates)} dates, J = 0, initial regret <= {sci_up(reg)}"
          f" (player {regs.index(reg)}), bound 4*B0*e^(-2T/3) = 16*4^-m = {sci_up(bound)}")


# ------------------------------------------------- 5. nine-state public signal
def solve_lin(Amat, b):
    m_ = len(b)
    a = [list(Amat[r]) + [b[r]] for r in range(m_)]
    for c in range(m_):
        piv = next(r for r in range(c, m_) if a[r][c] != 0)
        a[c], a[piv] = a[piv], a[c]
        for r in range(m_):
            if r != c and a[r][c] != 0:
                f = a[r][c] / a[c][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [a[r][m_] / a[r][r] for r in range(m_)]


p = fr(data["quit_probability"])
assert p == Fr(1, 4)
emit = data["public_emit"]
P = [[fr(x) for x in row] for row in data["public_transition"]]
Vf = [[fr(x) for x in row] for row in data["public_conditional_values"]]
for s, (k, l) in enumerate(pairs):
    i, j = (k + 1) % 3, (l + 1) % 3
    assert emit[s] == idx[(i, j)]
    a = [(Fr(u == k) - p * A[u][i]) / (1 - p) for u in range(3)]
    b = [(Fr(v == l) - p * D[v][j]) / (1 - p) for v in range(3)]
    assert min(a) >= 0 and min(b) >= 0 and sum(a) == 1 == sum(b)
    assert P[s] == [a[u] * b[v] for (u, v) in pairs]
# truthful values from the linear system V = p M[:,emit] + (1-p) P V
V = [[None] * n for _ in range(n)]
I_minus = [[Fr(s == t) - (1 - p) * P[s][t] for t in range(n)] for s in range(n)]
for r in range(n):
    col = solve_lin(I_minus, [p * M[r][emit[s]] for s in range(n)])
    for s in range(n):
        V[s][r] = col[s]
assert V == Vf
assert all(V[s][idx[(k, l)]] ==(k == pairs[s][0]) + (l == pairs[s][1])
           for s in range(n) for (k, l) in pairs)
regmax = Fr(0)
for i in range(n):
    beta = [Fr(1) if emit[s] == i else 1 - p for s in range(n)]
    wv = [Fr(0) if emit[s] == i else p * M[i][emit[s]] for s in range(n)]
    quit = [R(i, [i]) if emit[s] == i else p * R(i, [i, emit[s]]) + (1 - p) * R(i, [i]) for s in range(n)]

    def value(stop):
        Am = [[Fr(s == t) - (0 if s in stop else beta[s] * P[s][t]) for t in range(n)] for s in range(n)]
        rhs = [quit[s] if s in stop else wv[s] for s in range(n)]
        return solve_lin(Am, rhs)

    Uw = value(set())                        # Wait at every state: solvable, opponents absorb
    assert all(Uw[s] == V[s][i] for s in range(n))
    stop = set(range(n))
    while True:
        U = value(stop)
        cont = [wv[s] + beta[s] * sum(P[s][t] * U[t] for t in range(n)) for s in range(n)]
        new = {s for s in range(n) if quit[s] >= cont[s]}
        if new == stop:
            break
        stop = new
    assert all(U[s] >= quit[s] and U[s] >= cont[s] for s in range(n))
    for s in range(n):
        regmax = max(regmax, U[s] - V[s][i])
assert regmax == 0
two = min(1 - (1 - p * (emit[s] != i)) * sum(P[s][t] * (1 - p * (emit[t] != i)) for t in range(n))
          for s in range(n) for i in range(n))
first = min(p * sum(P[s][t] for t in range(n) if pairs[t][0] != pairs[s][0]) for s in range(n))
assert two == fr(data["exact_two_date_opponent_kill_min"]) and first == fr(data["first_coordinate_only_kill_lower"])
print(f"public signal: 9 states, actor (k+1,l+1) at (k,l) with p = {p}, transitions equal the rebuild;"
      f" truthful values solve the linear system and equal the file; J = 0; best deviation value from"
      f" every state for every player equals the truthful value (regret {regmax});"
      f" minimum two-date opponent quitting probability {two}; first-index change bound {first}")
print("PASS")
