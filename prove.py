"""Proof of Conjectures 6.3 and 6.4 of arXiv:2611.05623 by Radu's algorithm.
A_k(n) = [q^n] (f6/(f1 f2 f3))^k, i.e. M = 6, r = (r_1, r_2, r_3, r_6) = (-k, -k, -k, k).
For each claimed congruence A_k(m n + t) = 0 (mod 3^e): find N with (m, 6, N, r, t) in Delta*,
an r' making p + p* >= 0 at all cusps, compute nu, and check all t' in P_{m,r}(t), n <= floor(nu)
in exact integer arithmetic."""
from math import floor
from radu import *
def series(k, L):                    # exact integers: coefficients of F^k up to q^L
    def f(m):
        a = [0] * (L + 1); j = 0
        while True:
            e1, e2 = m * j * (3 * j - 1) // 2, m * j * (3 * j + 1) // 2
            if e1 > L: break
            s = -1 if j % 2 else 1; a[e1] += s
            if j and e2 <= L: a[e2] += s
            j += 1
        return a
    def mul(a, b):
        c = [0] * (L + 1)
        for i, x in enumerate(a):
            if x:
                for jj in range(L + 1 - i):
                    if b[jj]: c[i + jj] += x * b[jj]
        return c
    def inv(a):
        b = [0] * (L + 1); b[0] = 1
        for n in range(1, L + 1): b[n] = -sum(a[i] * b[n - i] for i in range(1, n + 1))
        return b
    F = mul(f(6), inv(mul(mul(f(1), f(2)), f(3)))); R = [1] + [0] * L
    for _ in range(k): R = mul(R, F)
    return R
claims = [("6.3", 6, 12, 10, 5), ("6.4(a)", 3, 12, 7, 4), ("6.4(a)", 3, 12, 11, 4),
          ("6.4(b)", 4, 6, 5, 3), ("6.4(b)", 7, 12, 11, 3), ("6.4(c)", 8, 18, 15, 5)]
for name, k, m, t, e in claims:
    rl = (-k, -k, -k, k); done = False
    for N in (6, 12, 30, 60):
        r = dict(zip(divisors(6), rl))
        if not all(in_delta_star(m, 6, N, r, t)): continue
        base = [p_mr(m, 6, r, 1, d) for d in divisors(N)]
        a = max(0, -floor(24 * min(base)))                 # r' = (a, 0, ..., 0): p* = a/24 at every cusp
        rpl = [a] + [0] * (len(divisors(N)) - 1); v = nu(m, 6, N, r, dict(zip(divisors(N), rpl)), min(P_set(m, 6, r, t)))
        conds, P, nn, v2 = check(m, 6, N, rl, t, rpl); assert v == v2 and all(conds) and min(nn) >= 0
        L = m * floor(v) + max(P); A = series(k, L); u = 3 ** e
        res = {tp: all(A[m * n + tp] % u == 0 for n in range(floor(v) + 1)) for tp in P}
        mn = min((A[m * n + t] and min(i for i in range(60) if A[m * n + t] % 3 ** (i + 1)) ) for n in range(floor(v) + 1) if A[m * n + t])
        print(f"Conj {name}: A_{k}({m}n+{t}) mod 3^{e}: N={N} r'={rpl} P={P} nu={v} floor={floor(v)} min(p+p*)={min(nn)}"
              f" | checked n<= {floor(v)}: {res} | min 3-adic valuation on t in range: {mn}")
        done = True; break
    if not done: print(f"Conj {name}: A_{k}({m}n+{t}): no admissible N in (6, 12, 30, 60)")
