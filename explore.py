"""Exploration: 3-adic valuations of A_k(m n + t), A_k(n) = [q^n] (f6/(f1 f2 f3))^k.
usage: python explore.py N KMAX   -> writes explore_k{KMAX}_N{N}.json and prints maximal congruences.
A congruence (k, m, t, e) is printed when min v3 over the progression is e >= 1 and e is larger
than what any coarser progression m' | m already gives."""
import sys, json
import numpy as np
N = int(sys.argv[1]); KMAX = int(sys.argv[2]); E = 12; MOD = 3 ** E
MS = [m for m in range(1, 217) if 648 % m == 0]

def f(m):
    a = np.zeros(N + 1, dtype=np.int64); j = 0
    while True:
        e1, e2 = m * j * (3 * j - 1) // 2, m * j * (3 * j + 1) // 2
        if e1 > N: break
        s = -1 if j % 2 else 1; a[e1] += s
        if j and e2 <= N: a[e2] += s
        j += 1
    return a
def mul(a, b): return np.convolve(a, b)[:N + 1] % MOD
def inv(a):
    b = np.zeros(N + 1, dtype=np.int64); b[0] = 1; ar = a[1:]
    for n in range(1, N + 1): b[n] = (-int(np.dot(ar[:n] % MOD, b[n - 1::-1][:n] if n > 1 else b[:1]))) % MOD
    return b
def v3arr(x):
    v = np.zeros(len(x), dtype=np.int64); y = x.copy(); zero = (y == 0)
    for _ in range(E):
        d = (y % 3 == 0) & ~zero; v[d] += 1; y[d] //= 3
    v[zero] = E
    return v

F = mul(f(6), inv(mul(mul(f(1), f(2)), f(3))))
assert list(F[:6]) == [1, 1, 3, 5, 10, 15]
out = {}; P = np.zeros(N + 1, dtype=np.int64); P[0] = 1
for k in range(1, KMAX + 1):
    P = mul(P, F); v = v3arr(P); tab = {}
    for m in MS:
        tab[m] = [int(v[t::m].min()) for t in range(m)]
    res = []
    for m in MS:
        for t in range(m):
            e = tab[m][t]
            par = max([tab[d][t % d] for d in MS if d < m and m % d == 0], default=0)
            if e > par: res.append((m, t, e))
    out[k] = res
    print(k, " ".join(f"{m}n+{t}:3^{e}" for m, t, e in res), flush=True)
json.dump(out, open(f"explore_k{KMAX}_N{N}.json", "w"))
