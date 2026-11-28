"""Radu's algorithm (Radu 2009, Lemma 4.5; Radu-Sellers 2011, Lemma 2.4), as restated in
arXiv:2110.14159 and arXiv:1709.02584.  For c_r(n) = [q^n] prod_{d|M} (q^d;q^d)^{r_d}:
if (m, M, N, r, t) is in Delta*, r' in R(N), p_{m,r}(g) + p*_{r'}(g) >= 0 at the double coset
representatives g = [[1,0],[d,1]], d | N (valid when N or N/2 is squarefree), then
c_r(mn+t') = 0 (mod u) for all t' in P_{m,r}(t) and 0 <= n <= floor(nu) implies it for all n."""
from fractions import Fraction as Fr
from math import gcd, floor
import itertools
def divisors(n): return [d for d in range(1, n + 1) if n % d == 0]
def squarefree(n): return all(n % (p * p) for p in range(2, n + 1))
def index(N):
    r = Fr(N)
    for p in range(2, N + 1):
        if N % p == 0 and all(p % q for q in range(2, p)): r *= Fr(p + 1, p)
    return r
def P_set(m, M, r, t):
    S = sum(d * r[d] for d in divisors(M)); out = set()
    for s in range(1, 24 * m):
        if gcd(s, 24 * m) != 1: continue
        if not any((x * x - s) % (24 * m) == 0 for x in range(1, 24 * m)): continue
        assert (s - 1) % 24 == 0
        out.add((t * s + (s - 1) // 24 * S) % m)
    return sorted(out)
def in_delta_star(m, M, N, r, t):
    k = gcd(m * m - 1, 24); D = divisors(M)
    prod = 1
    for d in D: prod *= d ** abs(r[d])
    s = 0
    while prod % 2 == 0: prod //= 2; s += 1
    j = prod
    c1 = all(N % p == 0 for p in range(2, m + 1) if m % p == 0 and all(p % q for q in range(2, p)))
    c2 = all((m * N) % d == 0 for d in D if r[d] != 0)
    c3 = (k * N * sum(Fr(r[d] * m * N, d) for d in D)) % 24 == 0
    c4 = (k * N * sum(r[d] for d in D)) % 8 == 0
    c5 = N % (24 * m // gcd(-24 * k * t - k * sum(d * r[d] for d in D), 24 * m)) == 0
    c6 = True if m % 2 else ((k * N) % 4 == 0 and (s * N) % 8 == 0) or (s % 2 == 0 and ((1 - j) * N) % 8 == 0)
    return [c1, c2, c3, c4, c5, c6]
def p_mr(m, M, r, a, c):
    k = gcd(m * m - 1, 24)
    return min(Fr(1, 24) * sum(Fr(r[d] * gcd(d * (a + k * lam * c), m * c) ** 2, d * m) for d in divisors(M)) for lam in range(m))
def p_star(N, rp, c): return Fr(1, 24) * sum(Fr(rp[d] * gcd(d, c) ** 2, d) for d in divisors(N))
def nu(m, M, N, r, rp, tmin):
    return (Fr(1, 24) * ((sum(r[d] for d in divisors(M)) + sum(rp[d] for d in divisors(N))) * index(N) - sum(d * rp[d] for d in divisors(N)))
            - Fr(1, 24 * m) * sum(d * r[d] for d in divisors(M)) - Fr(tmin, m))
def check(m, M, N, rl, t, rpl):
    r = dict(zip(divisors(M), rl)); rp = dict(zip(divisors(N), rpl))
    assert squarefree(N) or (N % 2 == 0 and squarefree(N // 2)), "coset representatives not justified"
    conds = in_delta_star(m, M, N, r, t); P = P_set(m, M, r, t)
    nonneg = [p_mr(m, M, r, 1, d) + p_star(N, rp, d) for d in divisors(N)]
    return conds, P, nonneg, nu(m, M, N, r, rp, min(P))
def best_rprime(m, M, N, rl, t, box=range(-6, 60)):
    """smallest nu with r' supported on few divisors (small exhaustive search)"""
    r = dict(zip(divisors(M), rl)); D = divisors(N); base = [p_mr(m, M, r, 1, d) for d in D]
    P = P_set(m, M, r, t); best = None
    for supp in itertools.combinations(range(len(D)), 2):
        for vals in itertools.product(box, repeat=2):
            rpl = [0] * len(D)
            for i, v in zip(supp, vals): rpl[i] = v
            rp = dict(zip(D, rpl))
            if all(b + p_star(N, rp, d) >= 0 for b, d in zip(base, D)):
                v = nu(m, M, N, r, rp, min(P))
                if best is None or v < best[0]: best = (v, rpl)
    return best
if __name__ == "__main__":
    tests = [((15, 3, 15, (-3, 3), 6, (30, 0, 0, 0)), [6], Fr(85, 3)),
             ((25, 3, 15, (-3, 3), 16, (50, 0, 0, 0)), [16, 21], Fr(709, 15)),
             ((125, 10, 10, (22, 1, -5, 0), 99, (13, 0, 0, 0)), [99], Fr(263, 12)),
             ((49, 14, 14, (4, 1, -1, 0), 33, (3, 0, 0, 0)), [19, 33, 40], Fr(545, 84)),
             ((12, 12, 12, (-2, 1, 2, 0, -1, 2), 2, (10, 0, 0, 0, 0, 0)), [2], None),
             ((48, 12, 12, (-2, 1, 2, 0, -1, 2), 23, (40, 0, 0, 0, 0, 0)), [23], None)]
    exp_floor = {4: 11, 5: 39}
    for i, (args, P, v) in enumerate(tests):
        conds, Pg, nn, vg = check(*args)
        ok = all(conds) and Pg == P and min(nn) >= 0 and (vg == v if v is not None else floor(vg) == exp_floor[i])
        print("test", i, "OK" if ok else "MISMATCH", conds, Pg, vg, floor(vg), "min p+p* =", min(nn))
