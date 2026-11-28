"""Yaqubi-Mirzavaziri (arXiv:2611.05623): A_k(n) = [q^n] F^k, F = f6/(f1 f2 f3),
f_m = prod (1 - q^{mj}).  Numerical test of Conjectures 6.3 and 6.4:
  6.3  A_6(12n+10) = 0 mod 3^5 (exact power)
  6.4  A_3(12n+7) = A_3(12n+11) = 0 mod 3^4;  A_4(6n+5) = 0 mod 3^3;  A_7(12n+11) = 0 mod 3^3;
       A_8(18n+15) = 0 mod 3^5
Usage: python pds.py N      (coefficients up to q^N, arithmetic mod 3^9)"""
import sys
import numpy as np
N = int(sys.argv[1]); MOD = 3 ** 9
def euler(m):                       # f_m as dense array
    a = np.zeros(N + 1, dtype=np.int64); j = 0
    while True:
        e1, e2 = m * j * (3 * j - 1) // 2, m * j * (3 * j + 1) // 2
        if e1 > N: break
        s = -1 if j % 2 else 1
        a[e1] += s
        if j and e2 <= N: a[e2] += s
        j += 1
    return a % MOD
def mul(a, b):                      # truncated product mod MOD; split to stay inside int64
    lo, hi = b % 243, b // 243
    r = np.convolve(a, lo)[:N + 1] % MOD
    r = (r + 243 * (np.convolve(a, hi)[:N + 1] % MOD)) % MOD
    return r
def inv(a):                         # 1/a for a[0] = 1, Newton iteration
    b = np.zeros(N + 1, dtype=np.int64); b[0] = 1; n = 1
    while n <= N:
        n *= 2
        t = mul(a, b); t = (-t) % MOD; t[0] = (t[0] + 2) % MOD
        b = mul(b, t); b[min(n, N + 1):] = 0
    return b
F = mul(euler(6), inv(mul(mul(euler(1), euler(2)), euler(3))))
print("F starts", F[:8], "(expect 1 1 3 5 10 ...)")
P = {1: F}
for k in range(2, 9): P[k] = mul(P[k - 1], F)
print("A_2(4) =", P[2][4], "(paper: 39)")
def v3(x):
    if x == 0: return 9
    v = 0
    while x % 3 == 0: x //= 3; v += 1
    return v
def test(k, m, r, e):
    vals = P[k][r::m]; vs = np.array([v3(int(x)) for x in vals])
    bad = np.flatnonzero(vs < e)
    print(f"A_{k}({m}n+{r}) mod 3^{e}: {len(vals)} terms, min 3-adic valuation {vs.min()}"
          + (f", FAILS first at n={bad[0]} (value mod 3^9 = {int(vals[bad[0]])})" if len(bad) else ", holds")
          + f"; first values of v3: {vs[:12].tolist()}")
test(2, 12, 10, 3)                  # proved in the paper (Thm 3.17(c)), sanity check
test(6, 12, 10, 5); test(3, 12, 7, 4); test(3, 12, 11, 4); test(4, 6, 5, 3); test(7, 12, 11, 3); test(8, 18, 15, 5)
